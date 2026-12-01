"""Servidor Flask da interface de tela única.

O servidor **não** reimplementa leitura de VCF, validação, anotação, transmissão, penetrância, sobrevivência nem
cálculo de risco: tudo isso continua em `pipeline.executar`, que é chamado tal como a CLI o chama. O que existe
aqui é só o que faltava para a tela funcionar:

1. receber os três arquivos e recusar a execução quando algum falta ou está inválido;
2. ler o CSV cadastral do paciente (`paciente.ler_csv_paciente`);
3. chamar `pipeline.executar` com os mesmos argumentos da CLI;
4. serializar para JSON o que o pipeline já devolveu (`resumo`, `combinado`, `curvas`, tabelas, figuras);
5. oferecer o download do resultado: a tabela de estimativas em CSV e o relatório em PDF (`relatorio_pdf`).

A escolha do Flask segue o que o artigo de referência documenta para a aplicação dele (Python + Flask); o restante
da pilha do artigo (TypeScript/React em deploy na Vercel) não foi adotado, para não introduzir Node e uma etapa de
build num artefato que é Python puro. A página é HTML/CSS/JS sem build e sem dependência de rede.
"""

from __future__ import annotations

import csv
import datetime as _dt
import io
import json
import os
import re
import shutil
import tempfile
import threading
import traceback
import uuid
import warnings
from pathlib import Path

os.environ.setdefault("PYTENSOR_FLAGS", "cxx=")

import numpy as np
import pandas as pd

from .. import AVISO_LEGAL, DELIMITACAO_PERSONALIZACAO, __version__
from ..calibracao import carregar_parametros
from ..ingestao import MontagemDivergente
from ..linhagem import PARENTESCOS, ErroLinhagem
from ..paciente import MODELO_CSV, ErroCSVPaciente, interpretar_repeticoes, ler_csv_paciente
from ..sobrevivencia import QUALQUER
from . import relatorio_pdf

EXTENSOES = {"csv_paciente": (".csv",), "vcf_mae": (".vcf",), "vcf_pai": (".vcf",)}
ROTULOS = {
    "csv_paciente": "CSV com os dados do paciente",
    "vcf_mae": "VCF da mãe",
    "vcf_pai": "VCF do pai",
}
# Parentescos que a tela oferece, na ordem em que aparecem no seletor (linhagem materna, depois paterna).
OPCOES_PARENTESCO = [
    {"valor": p, "rotulo": PARENTESCOS[p][1], "linhagem": PARENTESCOS[p][0]}
    for p in ("mae", "avo_materna", "avo_materno", "tio_materno", "pai", "avo_paterna", "avo_paterno", "tio_paterno")
]
# Figuras que a tela pode pedir de volta: as que `pipeline.executar` grava em `figuras/`.
FIGURAS_PERMITIDAS = {
    "figura_01_dag.png",
    "figura_04_risco_temporal.png",
    "figura_05_idade_inicio.png",
    "figura_06_aderencia.png",
    "figura_08_hazard.png",
}
TAMANHO_MAXIMO = 64 * 1024 * 1024  # 64 MB por requisição
# Download do resultado. A resposta de cada análise fica gravada na pasta da execução, e é dela que o PDF é
# montado; assim o PDF repete o que a tela mostrou. O identificador da execução é conferido antes de qualquer
# acesso ao disco, e a trava faz com que duas requisições simultâneas gerem o mesmo PDF uma única vez.
ARQUIVO_RESPOSTA = "resposta.json"
ARQUIVOS_DE_DOWNLOAD = ("relatorio.pdf", "estimativas.csv")
ID_EXECUCAO = re.compile(r"[0-9a-f]{16}")
_TRAVA_PDF = threading.Lock()
_NUMERO_DECIMAL = re.compile(r"-?\d+\.\d+(?:[eE][+-]?\d+)?")


def _csv_para_planilha(caminho: Path) -> str:
    """Tabela CSV gravada pelo pipeline, reescrita para planilha em português: ponto e vírgula entre as colunas e
    vírgula decimal. As células são copiadas como texto, sem conversão numérica: nenhum dígito muda, os inteiros
    continuam inteiros e as células vazias continuam vazias."""
    saida = io.StringIO()
    escritor = csv.writer(saida, delimiter=";", lineterminator="\n")
    with open(caminho, encoding="utf-8", newline="") as f:
        for n, linha in enumerate(csv.reader(f)):
            escritor.writerow(
                linha if n == 0 else [c.replace(".", ",") if _NUMERO_DECIMAL.fullmatch(c) else c for c in linha]
            )
    return saida.getvalue()


# Delimitação da personalização: texto único do pacote (ela_preditivo.DELIMITACAO_PERSONALIZACAO),
# para que a tela e o relatório digam exatamente a mesma coisa.
LIMITACOES = list(DELIMITACAO_PERSONALIZACAO)


def _numero(v):
    """Converte escalares do NumPy/pandas para tipos JSON, trocando NaN/inf por None."""
    if v is None:
        return None
    if isinstance(v, (np.bool_, bool)):
        return bool(v)
    if isinstance(v, (np.integer,)):
        return int(v)
    if isinstance(v, (np.floating, float)):
        f = float(v)
        return None if not np.isfinite(f) else f
    if isinstance(v, (np.str_, str)):
        return str(v)
    if pd.isna(v):
        return None
    return v


def _registros(df: pd.DataFrame) -> list[dict]:
    return [{c: _numero(v) for c, v in linha.items()} for _, linha in df.iterrows()]


def _curvas_json(curvas: pd.DataFrame, passo: int = 2) -> list[dict]:
    """Séries F(t) e banda de 95 % por unidade, subamostradas para a tela (o CSV completo continua em curvas.csv)."""
    saida = []
    for unidade, c in curvas.groupby("unidade", sort=False):
        c = c.iloc[::passo]
        saida.append(
            {
                "unidade": str(unidade),
                "combinado": str(unidade) == QUALQUER,
                "t": [_numero(x) for x in c["t"]],
                "F": [_numero(x) for x in c["F"]],
                "F_q025": [_numero(x) for x in c["F_q025"]],
                "F_q975": [_numero(x) for x in c["F_q975"]],
            }
        )
    return saida


def _coletar_laudos(formulario, enviados, laudo_do_csv: dict) -> tuple[dict, list[str]]:
    """Junta o laudo digitado na tela com o das colunas do CSV; devolve (laudo, problemas, ignorados).

    A expansão GGGGCC não é lida de VCF de variantes curtas (TCC 4.2.1): ela entra por laudo laboratorial. A
    tela oferece um campo por parente, ao lado do arquivo, e o CSV continua aceitando `c9orf72_<parentesco>`.
    Divergência entre os dois é recusada em vez de resolvida em silêncio, para não deixar o usuário sem saber
    qual valor foi usado.
    """
    problemas: list[str] = []
    parentescos_enviados = {p for p, _ in enviados}
    # Um laudo só serve se houver um parente correspondente na análise: sem arquivo, não há linhagem a que
    # prendê-lo. Em vez de usá-lo em silêncio (ou de ecoá-lo como se tivesse sido usado), ele é descartado e
    # o descarte é informado.
    laudo = {k: v for k, v in (laudo_do_csv or {}).items() if k in parentescos_enviados}
    ignorados = [k for k in (laudo_do_csv or {}) if k not in parentescos_enviados]
    for i, (parentesco, _) in enumerate(enviados):
        bruto = (formulario.get(f"c9orf72_{i}") or "").strip()
        if not bruto:
            continue
        try:
            valor = interpretar_repeticoes(bruto, parentesco)
        except ErroCSVPaciente as exc:
            problemas.extend(exc.problemas)
            continue
        if valor is None:
            continue
        do_csv = laudo.get(parentesco)
        if do_csv is not None and do_csv != valor:
            problemas.append(
                f"{PARENTESCOS[parentesco][1]}: o laudo digitado na tela ({bruto}) não bate com a coluna "
                f"c9orf72_{parentesco} do CSV ({do_csv}); corrija um dos dois"
            )
            continue
        laudo[parentesco] = valor
    return laudo, problemas, ignorados


def _coletar_entrada(arquivos, formulario) -> tuple[object, list[tuple[str, object]], list[str]]:
    """Valida a entrada e devolve (CSV, [(parentesco, arquivo)], problemas), bloqueando a execução se houver erro.

    Dois formatos são aceitos, para não quebrar quem já integrava com a versão anterior:

    - **clássico**: campos `vcf_mae` e `vcf_pai`;
    - **por parentesco**: um ou mais `vcf_<i>`, cada um com um `parentesco_<i>` declarando de quem é o arquivo.

    O parentesco não pode ser deduzido do arquivo e é determinante para o cálculo — um avô contribui metade do
    que o genitor contribuiria —, por isso é obrigatório e sempre explícito.
    """
    problemas: list[str] = []
    csv_paciente = arquivos.get("csv_paciente")
    if csv_paciente is None or not (csv_paciente.filename or "").strip():
        problemas.append(f"{ROTULOS['csv_paciente']}: arquivo obrigatório não enviado")
    elif not csv_paciente.filename.lower().endswith(".csv"):
        problemas.append(f"{ROTULOS['csv_paciente']}: '{csv_paciente.filename}' não tem a extensão esperada (.csv)")

    enviados: list[tuple[str, object]] = []
    if arquivos.get("vcf_mae") is not None or arquivos.get("vcf_pai") is not None:
        for campo, parentesco in (("vcf_mae", "mae"), ("vcf_pai", "pai")):
            f = arquivos.get(campo)
            if f is None or not (f.filename or "").strip():
                problemas.append(f"{ROTULOS[campo]}: arquivo obrigatório não enviado")
            elif not f.filename.lower().endswith(".vcf"):
                problemas.append(f"{ROTULOS[campo]}: '{f.filename}' não tem a extensão esperada (.vcf)")
            else:
                enviados.append((parentesco, f))
    else:
        indices = sorted({int(k.split("_")[1]) for k in arquivos if k.startswith("vcf_") and k.split("_")[1].isdigit()})
        for i in indices:
            f = arquivos.get(f"vcf_{i}")
            parentesco = (formulario.get(f"parentesco_{i}") or "").strip()
            nome = (f.filename or "").strip() if f is not None else ""
            if not nome:
                continue
            if not nome.lower().endswith(".vcf"):
                problemas.append(f"'{nome}' não tem a extensão esperada (.vcf)")
            elif parentesco not in PARENTESCOS:
                problemas.append(f"'{nome}': informe de quem é o arquivo (parentesco não declarado ou desconhecido)")
            else:
                enviados.append((parentesco, f))
        if not enviados and not problemas:
            problemas.append("Envie pelo menos um arquivo VCF e informe de quem ele é")

    vistos: dict[str, str] = {}
    for parentesco, f in enviados:
        if parentesco in vistos:
            problemas.append(
                f"{PARENTESCOS[parentesco][1]}: mais de um arquivo com o mesmo parentesco "
                f"('{vistos[parentesco]}' e '{f.filename}'); escolha um só"
            )
        vistos[parentesco] = f.filename
    return csv_paciente, enviados, problemas


def _texto_laudo(laudo: dict) -> str:
    """Laudo efetivamente usado, por parentesco, para a tela confirmar ao usuário."""
    if not laudo:
        return "não informado"

    def _v(v):
        return " / ".join(str(x) for x in v) if isinstance(v, tuple) else str(v)

    return "; ".join(f"{PARENTESCOS[k][1]}: {_v(v)} repetições" for k, v in laudo.items() if k in PARENTESCOS)


def _linhagens_json(r, caminhos) -> list[dict]:
    """Como cada linhagem foi resolvida, para a tela mostrar a origem e o τ de cada uma."""
    vetor = r.get("vetor")
    if vetor is None or vetor.empty:
        return []
    saida = []
    for lado, nome in (("mae", "materna"), ("pai", "paterna")):
        primeira = vetor.iloc[0]
        tau = primeira.get(f"tau_{lado}")
        implicito = tau is None or (isinstance(tau, float) and pd.isna(tau))
        saida.append(
            {
                "linhagem": nome,
                "origem": str(primeira.get(f"origem_{lado}") or ("mãe" if lado == "mae" else "pai")),
                "reconstruida": (not implicito) and float(primeira.get(f"fator_{lado}", 1.0)) != 1.0,
                "taus": [
                    {
                        "variante": str(l.variante),
                        "tau": _numero(l[f"dosagem_{lado}"] / 2.0 if implicito else l[f"tau_{lado}"]),
                    }
                    for _, l in vetor.iterrows()
                ],
            }
        )
    return saida


def criar_app(
    raiz_execucoes: str | Path | None = None, base_clinvar=None, n: int = 10_000, seed: int = 42, motor: str = "pymc"
):
    """Cria o app Flask. `n`, `seed` e `motor` são os mesmos padrões da CLI (`ela-preditivo executar`)."""
    try:
        from flask import Flask, abort, jsonify, render_template, request, send_file
    except ModuleNotFoundError as exc:  # pragma: no cover - depende do extra opcional
        raise ModuleNotFoundError(
            'a interface precisa do Flask: instale com  pip install -e "./ela_preditivo[interface]"'
        ) from exc

    from .. import pipeline, sobrevivencia

    app = Flask(__name__)
    app.config["MAX_CONTENT_LENGTH"] = TAMANHO_MAXIMO
    app.config["RAIZ_EXECUCOES"] = Path(raiz_execucoes or tempfile.mkdtemp(prefix="ela_preditivo_interface_"))
    app.config["RAIZ_EXECUCOES"].mkdir(parents=True, exist_ok=True)
    app.config["BASE_CLINVAR"] = base_clinvar
    app.config["N"], app.config["SEED"], app.config["MOTOR"] = n, seed, motor

    @app.get("/")
    def pagina():
        return render_template("index.html", versao=__version__, aviso=AVISO_LEGAL)

    @app.get("/api/modelo-csv")
    def modelo_csv():
        from flask import Response

        return Response(
            MODELO_CSV,
            mimetype="text/csv; charset=utf-8",
            headers={"Content-Disposition": "attachment; filename=modelo_paciente.csv"},
        )

    @app.get("/api/figura/<execucao>/<nome>")
    def figura(execucao: str, nome: str):
        if nome not in FIGURAS_PERMITIDAS:
            abort(404)
        caminho = app.config["RAIZ_EXECUCOES"] / execucao / "figuras" / nome
        if ".." in execucao or "/" in execucao or not caminho.is_file():
            abort(404)
        return send_file(caminho, mimetype="image/png")

    @app.get("/api/relatorio/<execucao>/<arquivo>")
    def baixar(execucao: str, arquivo: str):
        """Download do resultado de uma análise: `estimativas.csv` (a Tabela 3 da execução, pronta para planilha
        em português) ou `relatorio.pdf` (gerado na primeira vez e reaproveitado depois)."""
        if arquivo not in ARQUIVOS_DE_DOWNLOAD or not ID_EXECUCAO.fullmatch(execucao):
            abort(404)
        saida = app.config["RAIZ_EXECUCOES"] / execucao
        if arquivo == "estimativas.csv":
            tabela = saida / "tabelas" / "tabela_03_risco_vitalicio.csv"
            if not tabela.is_file():
                abort(404)
            from flask import Response

            # mesmas colunas e valores da Tabela 3; muda só a escrita, e a marca de UTF-8 no início faz a
            # planilha acertar os acentos
            return Response(
                ("\ufeff" + _csv_para_planilha(tabela)).encode("utf-8"),
                mimetype="text/csv",
                headers={"Content-Disposition": f"attachment; filename=estimativas_{execucao}.csv"},
            )
        resposta = saida / ARQUIVO_RESPOSTA
        if not resposta.is_file():
            abort(404)
        destino = saida / "relatorio.pdf"
        with _TRAVA_PDF:
            if not destino.is_file():
                try:
                    relatorio_pdf.gerar_pdf(json.loads(resposta.read_text(encoding="utf-8")), saida, destino)
                except Exception:  # pragma: no cover - falha inesperada na montagem do PDF
                    app.logger.error("falha ao gerar o PDF: %s", traceback.format_exc())
                    abort(500)
        return send_file(
            destino,
            mimetype="application/pdf",
            as_attachment=True,
            download_name=f"relatorio_ela_preditivo_{execucao}.pdf",
        )

    @app.get("/api/parentescos")
    def parentescos():
        return jsonify({"opcoes": OPCOES_PARENTESCO})

    def _responder(corpo: dict, saida: Path):
        """Devolve a resposta da análise e grava na pasta da execução os mesmos bytes que a tela recebe."""
        resposta = jsonify(corpo)
        (saida / ARQUIVO_RESPOSTA).write_bytes(resposta.get_data())
        return resposta

    @app.post("/api/analisar")
    def analisar():
        csv_paciente, enviados, problemas = _coletar_entrada(request.files, request.form)
        if problemas:
            return jsonify({"ok": False, "etapa": "arquivos", "problemas": problemas}), 400

        par = carregar_parametros(None)
        try:
            dados = ler_csv_paciente(csv_paciente.stream, horizonte=par.horizonte_anos)
        except ErroCSVPaciente as exc:
            return jsonify({"ok": False, "etapa": "csv", "problemas": exc.problemas}), 400
        except ValueError as exc:
            return jsonify({"ok": False, "etapa": "csv", "problemas": [str(exc)]}), 400

        execucao = uuid.uuid4().hex[:16]
        saida = app.config["RAIZ_EXECUCOES"] / execucao
        entrada = saida / "entrada"
        entrada.mkdir(parents=True, exist_ok=True)
        caminhos = {}
        for parentesco, arquivo in enviados:
            destino = entrada / f"{parentesco}.vcf"
            arquivo.save(destino)
            caminhos[parentesco] = destino

        # Com exatamente mãe e pai, chama-se o caminho clássico, idêntico ao de sempre; com qualquer outro
        # conjunto de parentes, a linhagem é reconstruída por `linhagem.py`.
        classico = set(caminhos) == {"mae", "pai"}
        extras = {} if classico else {"familiares": [{"parentesco": p, "vcf": c} for p, c in caminhos.items()]}
        kwargs_csv = dados.kwargs_pipeline()
        laudo, problemas_laudo, laudos_ignorados = _coletar_laudos(
            request.form, enviados, kwargs_csv.get("laudo_c9orf72") or {}
        )
        if problemas_laudo:
            shutil.rmtree(saida, ignore_errors=True)
            return jsonify({"ok": False, "etapa": "csv", "problemas": problemas_laudo}), 400
        kwargs_csv["laudo_c9orf72"] = laudo or None

        capturados: list[warnings.WarningMessage] = []
        try:
            with warnings.catch_warnings(record=True) as capturados:
                warnings.simplefilter("always")
                r = pipeline.executar(
                    caminhos.get("mae"),
                    caminhos.get("pai"),
                    saida,
                    n=app.config["N"],
                    seed=app.config["SEED"],
                    motor=app.config["MOTOR"],
                    base_clinvar=app.config["BASE_CLINVAR"],
                    **extras,
                    **kwargs_csv,
                )
        except ErroLinhagem as exc:
            shutil.rmtree(saida, ignore_errors=True)
            return jsonify({"ok": False, "etapa": "arquivos", "problemas": exc.problemas}), 400
        except MontagemDivergente as exc:
            shutil.rmtree(saida, ignore_errors=True)
            return jsonify({"ok": False, "etapa": "vcf", "problemas": [str(exc)]}), 400
        except (ValueError, KeyError) as exc:
            shutil.rmtree(saida, ignore_errors=True)
            return jsonify({"ok": False, "etapa": "vcf", "problemas": [str(exc)]}), 400
        except Exception as exc:  # pragma: no cover - falha inesperada: devolve mensagem legível, não stack trace
            app.logger.error("falha na análise: %s", traceback.format_exc())
            shutil.rmtree(saida, ignore_errors=True)
            return jsonify({"ok": False, "etapa": "execucao", "problemas": [f"{type(exc).__name__}: {exc}"]}), 500

        for k in laudos_ignorados:
            dados.avisos.append(
                f"O CSV traz a coluna c9orf72_{k}, mas nenhum arquivo VCF de {PARENTESCOS[k][1]} foi enviado: "
                "esse laudo não foi usado, porque não há linhagem a que associá-lo."
            )
        if not laudo:
            dados.avisos.append(
                "Nenhum laudo de repetições do C9orf72 foi informado. A expansão GGGGCC não é detectada por VCF "
                "de variantes curtas (TCC 4.2.1): sem o laudo, o C9orf72 não entra na análise, mesmo que a "
                "família o tenha. Se houver laudo, informe o número de repetições no campo ao lado do arquivo "
                "do parente, ou na coluna c9orf72_<parentesco> do CSV."
            )
        avisos = (
            list(dados.avisos)
            + list(r.get("avisos_linhagem") or [])
            + [str(w.message) for w in capturados if issubclass(w.category, UserWarning)]
        )
        corpo = {
            "ok": True,
            "execucao": execucao,
            "versao": __version__,
            "aviso_legal": AVISO_LEGAL,
            "gerado_em": _dt.datetime.now().strftime("%d/%m/%Y %H:%M"),
            "paciente": {**dados.resumo(), "laudo_c9orf72": _texto_laudo(laudo)},
            "avisos": avisos,
            "limitacoes": LIMITACOES,
            "entrada": {
                "n": app.config["N"],
                "seed": app.config["SEED"],
                "motor": app.config["MOTOR"],
                "horizonte": par.horizonte_anos,
            },
            "qualidade": {
                lado: {
                    "registros": ind["registros"],
                    "aprovados": ind["aprovados"],
                    "taxa_aprovacao": _numero(ind["taxa_aprovacao"]),
                    "anotadas": ind["anotadas"],
                    "montagem": ind["montagem"],
                    "montagem_coerente": bool(ind["montagem_coerente"]),
                    "por_classe": {str(k): int(v) for k, v in dict(ind["por_classe"]).items()},
                }
                for lado, ind in r["indicadores"].items()
            },
            "dosagens": _registros(r["vetor"]) if not r["vetor"].empty else [],
            "parentes": [
                {"parentesco": p, "rotulo": PARENTESCOS[p][1], "linhagem": PARENTESCOS[p][0]} for p in caminhos
            ],
            "linhagens": _linhagens_json(r, caminhos),
            "figuras": [],
            "tem_locus": r["res"] is not None,
            # a tabela de estimativas só existe quando há lócus de risco; o PDF existe sempre
            "downloads": {
                "pdf": f"/api/relatorio/{execucao}/relatorio.pdf",
                "csv": f"/api/relatorio/{execucao}/estimativas.csv" if r["res"] is not None else None,
            },
        }

        if r["res"] is None:
            # Nenhum lócus de risco utilizável: a tela mostra a explicação do relatório, não um resultado vazio
            corpo["mensagem"] = (
                "Nenhum lócus de risco utilizável foi encontrado nos genes-alvo (SOD1, C9orf72, TARDBP, FUS) a "
                "partir dos dois VCFs e do laudo informado. O relatório detalha o motivo variante a variante."
            )
            corpo["relatorio_md"] = Path(r["relatorio"]).read_text(encoding="utf-8")
            return _responder(corpo, saida)

        comb = r["combinado"]
        corpo.update(
            {
                "loci": _registros(r["resumo"]),
                "combinado": {k: _numero(v) for k, v in comb.items()},
                "curvas": _curvas_json(r["curvas"]),
                "relatorio_md": Path(r["relatorio"]).read_text(encoding="utf-8"),
                "figuras": [
                    {"nome": nome, "url": f"/api/figura/{execucao}/{nome}"}
                    for nome in (
                        "figura_04_risco_temporal.png",
                        "figura_08_hazard.png",
                        "figura_05_idade_inicio.png",
                        "figura_01_dag.png",
                    )
                    if (saida / "figuras" / nome).is_file()
                ],
            }
        )
        if dados.idade_atual is not None:
            # mesma função que gera a Tabela 4, avaliada exatamente na idade informada no CSV
            cond = sobrevivencia.tabela_risco_condicional(
                r["res"], idades_atuais=(dados.idade_atual,), horizonte=par.horizonte_anos
            )
            corpo["condicional"] = _registros(cond)
        return _responder(corpo, saida)

    return app


def servir(host: str = "127.0.0.1", porta: int = 8000, debug: bool = False, **kwargs) -> None:
    """Sobe o servidor de desenvolvimento do Flask na tela única."""
    app = criar_app(**kwargs)
    print(f"ela_preditivo {__version__} — interface em http://{host}:{porta}\n{AVISO_LEGAL}")
    app.run(host=host, port=porta, debug=debug)
