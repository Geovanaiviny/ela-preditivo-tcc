"""Orquestração ponta a ponta: executar um caso (VCF materno + paterno), avaliar os cenários e rodar tudo."""

from __future__ import annotations

import datetime as _dt
import shutil
import time
from pathlib import Path

import numpy as np
import pandas as pd

from . import (
    AVISO_LEGAL,
    DELIMITACAO_PERSONALIZACAO,
    __version__,
    anotacao,
    avaliacao,
    cenarios,
    genotipo,
    ingestao,
    relatorio,
    sobrevivencia,
)
from .calibracao import carregar_parametros
from .monte_carlo import loci_de_vetor, simular_numpy
from .rede_bayesiana import simular_pymc


def _p(x) -> str:
    return f"{100 * x:.1f}%"


def _n(x) -> str:
    """Inteiro com separador de milhar em português (10.000)."""
    return f"{int(x):,}".replace(",", ".")


def _pct0(x) -> str:
    """Proporção em percentual sem casas; "—" quando não há denominador (arquivo sem registros, nada aprovado)."""
    return "—" if x is None or not np.isfinite(x) else f"{x:.0%}"


def _faixa_idade(p10, p90) -> str:
    """Percentis 10 e 90 da idade de início simulada; sem manifestação simulada não há de onde tirá-los."""
    return f"{p10:.0f}–{p90:.0f}" if np.isfinite(p10) and np.isfinite(p90) else "sem manifestação simulada"


def _texto_qualidade(ind: dict) -> str:
    est = ", ".join(f"{k}★: {v}" for k, v in ind["por_estrelas"].items()) or "—"
    return (
        f"montagem {ind['montagem']} ({'coerente' if ind['montagem_coerente'] else 'NÃO conferida'}); "
        f"{ind['aprovados']}/{ind['registros']} registros aprovados ({_pct0(ind['taxa_aprovacao'])}); "
        f"{ind['anotadas']} aprovados encontrados na base de anotação ({_pct0(ind['taxa_anotacao'])}; estado de revisão {est}); "
        f"classes {ind['por_classe']}; significado incerto: {ind['n_vus']} ({_pct0(ind['proporcao_vus'])} das anotadas); "
        f"classificação conflitante: {ind['n_conflitante']} ({_pct0(ind['proporcao_conflitante'])}); "
        f"risco com frequência > 1%: {ind['risco_com_frequencia_acima_1pct']}"
    )


def _laudo_txt(laudo: dict | None, rotulos: dict | None = None) -> str:
    if not laudo:
        return "não informado"
    return "; ".join(f"{(rotulos or {}).get(lado, lado)}: {v} repetições" for lado, v in laudo.items())


def _texto_regra(regra: dict | None) -> str:
    """Declaração da regra qualificada para classificação conflitante (TCC 4.2.2) com os critérios em vigor na execução;
    vazio quando a regra está desligada."""
    if not regra:
        return ""
    minimo, estrita = float(regra.get("maioria_minima", 0.5)), bool(regra.get("estrita", True))
    criterio = (
        "mais da metade" if (minimo == 0.5 and estrita) else f"{'mais de' if estrita else 'pelo menos'} {minimo:.0%}"
    )
    heranca = (
        " e o fenótipo de ELA declara o modo de herança" if bool(regra.get("exigir_heranca_declarada", True)) else ""
    )
    return (
        f" Classificação conflitante só sustenta risco pela regra qualificada: {criterio} das classificações"
        f" contadas na abertura do conflito é patogênica ou provavelmente patogênica{heranca}."
    )


# Saídas que cada função grava em `saida`. São apagadas no início da execução para que a pasta reflita uma única
# execução (sem tabelas ou figuras de uma rodada anterior ao lado do relatório novo); outros arquivos ficam intactos.
ARTEFATOS_EXECUCAO = (
    "tabelas",
    "figuras",
    "relatorio.md",
    "metadados.json",
    "curvas.csv",
    "variantes_ingeridas_anotadas.csv",
)
ARTEFATOS_AVALIACAO = ("tabelas", "figuras", "relatorio.md", "metadados.json", "estabilidade_execucoes.csv")
ARTEFATOS_TUDO = ("sinteticos", "cenarios", "avaliacao", "validacao", "cox", "tabelas", "README.md")


def _limpar_saida(saida: Path, artefatos) -> list[str]:
    """Apaga em `saida` as saídas de uma execução anterior (só os nomes conhecidos em `artefatos`) e garante a pasta."""
    saida = Path(saida)
    removidos = []
    for nome in artefatos:
        p = saida / nome
        if p.is_dir() and not p.is_symlink():
            shutil.rmtree(p)
            removidos.append(nome)
        elif p.exists() or p.is_symlink():
            p.unlink()
            removidos.append(nome)
    saida.mkdir(parents=True, exist_ok=True)
    return removidos


def executar(
    vcf_mae,
    vcf_pai,
    saida,
    sexo: str | None = None,
    idade_atual: float | None = None,
    n: int = 10_000,
    seed: int = 42,
    motor: str = "pymc",
    config=None,
    tabela_variantes=None,
    horizonte: float | None = None,
    rotulo: str = "",
    figuras: bool = True,
    laudo_c9orf72: dict | None = None,
    base_clinvar=None,
    amostra_mae: str | None = None,
    amostra_pai: str | None = None,
    familiares: list[dict] | None = None,
) -> dict:
    """Executa as três camadas para um casal e grava tabelas, figuras, relatório e metadados em `saida`.

    - `laudo_c9orf72`: {"mae": repetições, "pai": repetições} do laudo laboratorial (TCC 4.2.1; a expansão não é lida do VCF).
    - `base_clinvar`: caminho da base real do ClinVar (padrão: procura em `ELA_DADOS_BRUTOS`/`dados_reais/`); `False` usa só a tabela curada.
    - `tabela_variantes`: CSV no formato da tabela curada (padrão: `data/variantes_curadas.csv`), que complementa a base real.
    - `amostra_mae`/`amostra_pai`: nome da coluna de amostra num VCF multiamostra.
    - `familiares`: quando o VCF de um genitor não existe (por exemplo, por falecimento), a linhagem pode ser
      reconstruída a partir de avô, avó, tio ou tia. Lista de dicionários
      `{"parentesco": ..., "vcf": ..., "amostra": ..., "laudo_c9orf72": ...}`, com `parentesco` em
      `linhagem.PARENTESCOS`. Dado `familiares`, os argumentos `vcf_mae`/`vcf_pai` são ignorados e podem ser
      None; a marginalização sobre o genótipo não observado do genitor é exata (ver `linhagem.py`).
      Sem `familiares`, nada muda: o caminho clássico mãe + pai segue idêntico.
    """
    t_ini = time.perf_counter()
    saida = Path(saida)
    par = carregar_parametros(config)
    horizonte = float(horizonte or par.horizonte_anos)
    if idade_atual is not None and not (0 <= float(idade_atual) <= horizonte):
        raise ValueError(
            f"idade atual sem sintomas fora da faixa do modelo: {float(idade_atual):g} anos (aceito: de 0 a {horizonte:g})"
        )
    regioes = ingestao.carregar_regioes()
    # a regra qualificada para classificação conflitante vem do mesmo YAML dos demais parâmetros (`config`)
    regra = anotacao.regra_conflitante_padrao(config)
    tabela = anotacao.tabela_anotacao(base_real=base_clinvar, curada=tabela_variantes, regra=regra)
    fontes = tabela.attrs.get("fontes", {})
    laudo = {k: v for k, v in (laudo_c9orf72 or {}).items() if v is not None}
    # o laudo e os arquivos são conferidos antes de qualquer gravação: uma entrada recusada não deixa pasta de saída
    from . import repeticoes as _rep

    for _valor in laudo.values():
        _rep.alelos_do_laudo(_valor, par, tabela)

    # Camada 1: ingestão e anotação
    fontes_linhagem, avisos_linhagem, familiares_lidos = None, [], []
    if familiares:
        from . import linhagem as _lin

        for item in familiares:
            df = anotacao.anotar(
                ingestao.ler_vcf(item["vcf"], regioes, par.filtro_qualidade, amostra=item.get("amostra")),
                tabela,
                par.limiar_repeticoes,
            )
            familiares_lidos.append(
                _lin.Familiar(
                    parentesco=item["parentesco"],
                    anotadas=df,
                    arquivo=Path(item["vcf"]).name,
                    laudo_c9orf72=item.get("laudo_c9orf72", laudo.get(item["parentesco"]) if laudo else None),
                )
            )
        vetor, fontes_linhagem = _lin.vetor_linhagens(familiares_lidos, par, tabela)
        quadros = _lin.quadros_por_linhagem(fontes_linhagem, familiares_lidos)
        mae, pai = quadros["mae"], quadros["pai"]
        avisos_linhagem = _lin.avisos(fontes_linhagem, familiares_lidos)
        # laudo efetivamente informado, por parente (o que veio em `laudo_c9orf72` e o que veio em cada item)
        laudo = {f.parentesco: f.laudo_c9orf72 for f in familiares_lidos if f.laudo_c9orf72 is not None}
        perfil = genotipo.perfil_variantes(mae, pai)
        ing = {"mae": ingestao.resumo_ingestao(mae), "pai": ingestao.resumo_ingestao(pai)}
        ind = {"mae": anotacao.indicadores_qualidade(mae), "pai": anotacao.indicadores_qualidade(pai)}
    else:
        mae = anotacao.anotar(
            ingestao.ler_vcf(vcf_mae, regioes, par.filtro_qualidade, amostra=amostra_mae),
            tabela,
            par.limiar_repeticoes,
        )
        pai = anotacao.anotar(
            ingestao.ler_vcf(vcf_pai, regioes, par.filtro_qualidade, amostra=amostra_pai),
            tabela,
            par.limiar_repeticoes,
        )
        perfil = genotipo.perfil_variantes(mae, pai)
        ing = {"mae": ingestao.resumo_ingestao(mae), "pai": ingestao.resumo_ingestao(pai)}
        ind = {"mae": anotacao.indicadores_qualidade(mae), "pai": anotacao.indicadores_qualidade(pai)}
        vetor = genotipo.vetor_dosagem(mae, pai, par, laudo_c9orf72=laudo, tabela=tabela)
    # rótulo de cada lado nos textos: o genitor no caminho clássico; com `familiares`, a linhagem e quem a sustenta
    if fontes_linhagem is None:
        rot_lado = {"mae": "mãe", "pai": "pai"}
        sem_arquivo = {"mae": False, "pai": False}
        linhagem_de_parente = False
    else:
        rot_lado = {
            "mae": f"linhagem materna ({fontes_linhagem['materna'].rotulo})",
            "pai": f"linhagem paterna ({fontes_linhagem['paterna'].rotulo})",
        }
        sem_arquivo = {"mae": not fontes_linhagem["materna"].tem_dados, "pai": not fontes_linhagem["paterna"].tem_dados}
        linhagem_de_parente = any(f.tem_dados and not f.fontes[0].e_genitor for f in fontes_linhagem.values())
    nota_linhagem = (
        "Linhagem reconstruída a partir de parente: nessa linhagem a coluna de dosagem refere-se aos parentes que a "
        "sustentam, não ao genitor, e a transmissão usa a probabilidade τ da Tabela 14."
        if linhagem_de_parente
        else ""
    )
    descartados, uteis = vetor[vetor.descartado], vetor[~vetor.descartado]
    nota_descarte = (
        ""
        if descartados.empty
        else " Lóci de risco descartados por genótipo não determinado ou por chamada reprovada no filtro de qualidade "
        "num dos genitores (TCC 4.3; não entram no cálculo nem valem como dosagem 0): "
        + "; ".join(f"{r.gene} {r.variante} — {r.observacao}" for r in descartados.itertuples())
        + "."
    )
    # variantes aprovadas cuja classe `risco` veio da regra qualificada para classificação conflitante (TCC 4.2.2)
    _anot = pd.concat([mae, pai], ignore_index=True)
    _pela_regra = (
        _anot[_anot.aprovado & _anot.regra_qualificada.eq(True)].drop_duplicates(["gene", "nome_curto"])
        if "regra_qualificada" in _anot.columns
        else _anot.iloc[0:0]
    )
    # Declaração da regra qualificada na seção de qualidade: o leitor do relatório precisa saber que existe uma
    # exceção à regra binária da 4.2.2 mesmo nas execuções em que ela não aceitou nenhuma variante.
    txt_regra = _texto_regra(regra)
    nota_regra = (
        ""
        if _pela_regra.empty
        else " Variantes aceitas pela regra qualificada para classificação conflitante (TCC 4.2.2): "
        + "; ".join(f"{r.gene} {r.nome_curto or r.id} — {r.nota_regra}" for r in _pela_regra.itertuples())
        + "."
    )
    # variantes presentes (aprovadas, com o alelo alternativo) alcançadas pelas duas regras lidas do PhenotypeList:
    # herança recessiva declarada no registro e condição fora do espectro da ELA
    _presente = _anot.aprovado.astype(bool) & (pd.to_numeric(_anot.dosagem, errors="coerce").fillna(0) > 0)
    _nota = (
        _anot.nota_regra.fillna("").astype(str) if "nota_regra" in _anot.columns else pd.Series("", index=_anot.index)
    )
    _por_heranca = _anot[_presente & _nota.str.startswith(anotacao.MARCA_HERANCA)].drop_duplicates(
        ["gene", "nome_curto"]
    )
    _outra = _anot[_presente & (_anot.classe == anotacao.CLASSE_OUTRA_CONDICAO)]
    nota_heranca = (
        ""
        if _por_heranca.empty
        else " Herança recessiva usada no lugar do padrão do gene, porque o fenótipo de ELA do registro do ClinVar a "
        "declara: " + "; ".join(f"{r.gene} {r.nome_curto or r.id}" for r in _por_heranca.itertuples()) + "."
    )
    nota_outra = (
        ""
        if _outra.empty
        else " Variantes patogênicas no ClinVar para outra condição, sem a ELA entre as condições do registro, não "
        "contam como risco de ELA: "
        + "; ".join(
            f"{r.amostra}: {r.gene} {r.nome_curto or r.id} ({'; '.join(anotacao.condicoes_fora_do_espectro(r.fenotipos))})"
            for r in _outra.itertuples()
        )
        + "."
    )
    nota_regra = nota_regra + nota_heranca + nota_outra
    removidos = _limpar_saida(saida, ARTEFATOS_EXECUCAO)
    (saida / "tabelas").mkdir(parents=True, exist_ok=True)
    (saida / "figuras").mkdir(exist_ok=True)
    _anot.to_csv(saida / "variantes_ingeridas_anotadas.csv", index=False)

    def _qualidade_do_lado(lado: str) -> str:
        rot = rot_lado[lado][0].upper() + rot_lado[lado][1:]
        if sem_arquivo[lado]:
            return f"- {rot}: nenhum arquivo enviado."
        sem_metrica = ing[lado].get("sem_dp_ou_gq") or 0
        extra = (
            f"; {sem_metrica} registro(s) aprovado(s) sem DP ou GQ no VCF, não avaliado(s) pelo limiar correspondente do filtro"
            if sem_metrica
            else ""
        )
        return f"- {rot}: {_texto_qualidade(ind[lado])}{extra}."

    tabelas = [
        relatorio.salvar_tabela(
            perfil,
            saida / "tabelas",
            "tabela_01_variantes_anotadas",
            "Tabela 1 — Variantes aprovadas no filtro de qualidade e sua anotação, por genitor",
            f"Registros lidos/aprovados: {rot_lado['mae']} {ing['mae']['registros']}/{ing['mae']['aprovados']}, {rot_lado['pai']} {ing['pai']['registros']}/{ing['pai']['aprovados']}. "
            f"Reprovações: {rot_lado['mae']} {ing['mae']['por_motivo']}, {rot_lado['pai']} {ing['pai']['por_motivo']}. Base de anotação: {fontes.get('base_real') or 'tabela curada'}"
            f"{' (' + str(fontes.get('n_real')) + ' variantes do ClinVar + ' + str(fontes.get('n_curada_extra')) + ' da tabela curada)' if fontes.get('base_real') else ''}.",
        )
    ]
    figs = []
    secoes = [
        (
            "Entrada",
            (
                "Arquivos por parentesco: " + "; ".join(f"{f.rotulo} — `{f.arquivo}`" for f in familiares_lidos) + ". "
                if familiares_lidos
                else f"VCF materno: `{Path(vcf_mae).name}` (amostra {ing['mae']['amostra']}); VCF paterno: `{Path(vcf_pai).name}` (amostra {ing['pai']['amostra']}); "
            )
            + f"laudo do C9orf72: {_laudo_txt(laudo, {f.parentesco: f.rotulo for f in familiares_lidos})}; sexo do descendente: {sexo or 'não informado'}; "
            + f"idade atual sem sintomas: {idade_atual if idade_atual is not None else 'não informada'}; motor: {motor}; N = {_n(n)}; seed = {seed}; horizonte = {horizonte:.0f} anos.",
        ),
        (
            "Qualidade dos dados (TCC 4.2.3)",
            f"{_qualidade_do_lado('mae')}\n{_qualidade_do_lado('pai')}\n"
            f"- Base de anotação: {fontes.get('base_real') or 'apenas a tabela curada'}; "
            f"regra de classe: só Pathogenic/Likely pathogenic sustentam risco; significado incerto e classificações conflitantes não (TCC 4.2.2)."
            + txt_regra,
        ),
    ]
    meta_comum = dict(
        seed=seed,
        n=n,
        motor=motor,
        sexo=sexo,
        idade_atual=idade_atual,
        laudo_c9orf72=laudo or None,
        parametros=str(par.caminho),
        versao_parametros=par.versao,
        data_parametros=par.data,
        base_anotacao=fontes,
        vcf_mae=(None if familiares else str(vcf_mae)),
        vcf_pai=(None if familiares else str(vcf_pai)),
        montagem={"mae": ing["mae"]["montagem"], "pai": ing["pai"]["montagem"]},
        indicadores_qualidade=ind,
        loci_descartados=descartados.variante.tolist(),
        familiares=[{"parentesco": f.parentesco, "arquivo": f.arquivo} for f in familiares_lidos] or None,
        linhagens=(
            {lin: fonte.rotulo for lin, fonte in fontes_linhagem.items()} if fontes_linhagem is not None else None
        ),
        saida_limpa=removidos,
    )
    if not vetor.empty:
        tabelas.append(
            relatorio.salvar_tabela(
                vetor,
                saida / "tabelas",
                "tabela_01b_vetor_dosagem",
                "Tabela 1b — Vetor genotípico parental: dosagem alélica (0/1/2) por lócus de risco e P(portador) exata; "
                "lócus com genótipo não determinado num genitor fica marcado como descartado e não entra no cálculo (TCC 4.3)",
                nota_linhagem,
            )
        )
    # Linhagens reconstruídas a partir de parentes (módulo linhagem.py). Aditivo: só aparece quando o chamador
    # passou `familiares`; no caminho clássico mãe + pai nada disto é gravado.
    if fontes_linhagem is not None:
        from . import linhagem as _lin

        tabelas.append(
            relatorio.salvar_tabela(
                _lin.tabela_linhagens(fontes_linhagem, vetor),
                saida / "tabelas",
                "tabela_14_linhagens",
                "Tabela 14 — Reconstrução de cada linhagem: parente que a sustenta e probabilidade de transmissão "
                "τ, com a conta explicitada por lócus",
                "τ é a probabilidade de o descendente receber o alelo de risco por aquela linhagem. Com o "
                "genótipo do próprio genitor, τ = dosagem/2; com a linhagem reconstruída de avô, avó, tio ou tia, "
                "τ = (soma das dosagens das fontes / 2) × 1/2, que é a marginalização exata sobre o genótipo não "
                "observado do genitor.",
            )
        )
        tabelas.append(
            relatorio.salvar_tabela(
                _lin.tabela_limitacoes(),
                saida / "tabelas",
                "tabela_15_limitacoes_linhagens",
                "Tabela 15 — Reconstrução por parentes: o que é sustentado pelos dados e o que não é",
            )
        )
        resolucao = "; ".join(
            f"linhagem {lin}: {f.rotulo}" + ("" if f.tem_dados else " (sem dados)")
            for lin, f in fontes_linhagem.items()
        )
        secoes.append(
            (
                "Linhagens materna e paterna",
                f"{resolucao}. A transmissão de cada linhagem entra no modelo como uma probabilidade τ; quando o "
                "genitor não tem VCF, τ é obtido marginalizando o genótipo não observado dele a partir do parente "
                "disponível — marginalização exata, porque o descendente recebe um único alelo de cada linhagem e "
                "nada mais no modelo depende do genótipo do genitor. Ver a Tabela 14 para a conta por lócus e a "
                "Tabela 15 para as hipóteses e os limites."
                + ("\n\n" + "\n".join(f"- {a}" for a in avisos_linhagem) if avisos_linhagem else ""),
            )
        )

    # Transmissão do C9orf72 pelo comportamento das repetições (módulo repeticoes.py). Puramente aditivo: só
    # acrescenta tabelas quando há laudo de repetições, e não altera nenhum número já calculado — a equivalência
    # entre a transmissão alelo a alelo e a fórmula de dosagem é conferida e registrada na própria tabela.
    if laudo:

        # Laudo vindo de avô, avó, tio ou tia que sustenta a linhagem: os alelos do genitor não foram observados, então
        # a tabela de alelos é listada por parente e a transmissão alelo a alelo do casal (Tabela 12) não se aplica.
        _laudo_de_parente = fontes_linhagem is not None and any(
            f.tem_dados and not f.fontes[0].e_genitor and any(x.laudo_c9orf72 is not None for x in f.fontes)
            for f in fontes_linhagem.values()
        )
        if _laudo_de_parente:
            _tab_alelos = _rep.tabela_alelos(
                laudo,
                par,
                tabela,
                parentes=[(f.parentesco, f.rotulo) for f in familiares_lidos if f.parentesco in laudo],
            )
            _txt_alelos = "; ".join(
                f"{f.rotulo}: " + " e ".join(str(a) for a in _rep.alelos_do_laudo(laudo[f.parentesco], par, tabela))
                for f in familiares_lidos
                if f.parentesco in laudo
            )
        else:
            _alelos_m = _rep.alelos_do_laudo(laudo.get("mae"), par, tabela)
            _alelos_p = _rep.alelos_do_laudo(laudo.get("pai"), par, tabela)
            _tab_alelos = _rep.tabela_alelos(laudo, par, tabela)
            _eq = _rep.teste_equivalencia_com_dosagem(_alelos_m, _alelos_p)
        tabelas.append(
            relatorio.salvar_tabela(
                _tab_alelos,
                saida / "tabelas",
                "tabela_11_alelos_c9orf72",
                f"Tabela 11 — Alelos GGGGCC do C9orf72 informados no laudo, por {'parente' if _laudo_de_parente else 'genitor'}: "
                "número de repetições e classe pelo limiar de expansão",
                f"Limiar patogênico: {_tab_alelos.attrs['limiar_patogenico']} repetições; faixa intermediária a "
                f"partir de {_tab_alelos.attrs['limiar_intermediario']}. Alelo não dimensionado é o segundo alelo "
                "quando o laudo informa apenas o maior: sabe-se que não é expandido, e nenhuma contagem lhe é atribuída.",
            )
        )
        if not _laudo_de_parente:
            tabelas.append(
                relatorio.salvar_tabela(
                    _rep.distribuicao_transmissao(_alelos_m, _alelos_p),
                    saida / "tabelas",
                    "tabela_12_transmissao_c9orf72",
                    "Tabela 12 — Transmissão do C9orf72 alelo a alelo: genótipos possíveis do descendente em número "
                    "de repetições, com suas probabilidades",
                    f"P(portador de ≥ 1 alelo expandido) alelo a alelo = {_eq['p_portador_alelo_a_alelo']:.4f}, idêntica "
                    f"à fórmula de dosagem usada pelo artefato ({_eq['p_portador_por_dosagem']:.4f}; diferença "
                    f"{_eq['diferenca_absoluta']:.2e}). A representação por repetições é mais informativa — acompanha "
                    "alelos intermediários, que a dosagem descarta —, não um resultado diferente.",
                )
            )
        tabelas.append(
            relatorio.salvar_tabela(
                _rep.relatorio_limitacoes(par, laudo),
                saida / "tabelas",
                "tabela_13_limitacoes_c9orf72",
                "Tabela 13 — Modelagem do C9orf72 por repetições: o que os dados disponíveis sustentam e o que não "
                "sustentam (número de repetições, limiar de expansão, idade de início, instabilidade e antecipação)",
            )
        )
        _ant = _rep.parametros_antecipacao(par)
        # Antecipação como cenário comparativo: a idade de início do C9orf72 com e sem o deslocamento por geração.
        # A tabela só descreve o que o parâmetro representaria; nenhuma estimativa da execução o aplica.
        txt_antecipacao = ""
        if _ant["configurado"] and _ant["anos_por_geracao"]:
            _efeito = (
                _rep.efeito_antecipacao(par, sexo).drop(columns="ativo").assign(usado_nas_estimativas=[True, False])
            )
            tabelas.append(
                relatorio.salvar_tabela(
                    _efeito,
                    saida / "tabelas",
                    "tabela_13b_antecipacao_c9orf72",
                    "Tabela 13b — Antecipação no C9orf72: idade de início com e sem o deslocamento por geração, "
                    "como cenário comparativo",
                    f"Deslocamento de {_ant['anos_por_geracao']:.1f} ano(s) por geração; fonte e ressalvas do parâmetro "
                    "na Tabela 13. As estimativas deste relatório usam a curva sem antecipação: a segunda linha mostra "
                    "o que o parâmetro representaria e não entra em nenhum cálculo.",
                )
            )
            txt_antecipacao = (
                " A Tabela 13b mostra, como cenário comparativo, a idade mediana de início com e sem o deslocamento: "
                f"{_efeito.idade_mediana_anos.iloc[0]:.1f} anos sem antecipação e "
                f"{_efeito.idade_mediana_anos.iloc[1]:.1f} com ela."
            )
        secoes.append(
            (
                "Transmissão do C9orf72 por número de repetições",
                (
                    f"Alelos do laudo — {_txt_alelos}. O laudo é de parente que sustenta a linhagem: os alelos do "
                    "genitor não foram observados, então a transmissão alelo a alelo do casal (Tabela 12) não é "
                    "apresentada e a probabilidade de transmissão do alelo expandido vem de τ (Tabela 14). "
                    if _laudo_de_parente
                    else f"Alelos do laudo — mãe: {'; '.join(str(a) for a in _alelos_m)}; pai: "
                    f"{'; '.join(str(a) for a in _alelos_p)}. A transmissão é modelada alelo a alelo, com o número de "
                    "repetições conservado, e reproduz exatamente a P(portador) da representação por dosagem "
                    f"(diferença {_eq['diferenca_absoluta']:.0e}); o ganho é descritivo. "
                )
                + (
                    f"Antecipação marcada como ativa no YAML ({_ant['anos_por_geracao']:.1f} ano(s) por geração), "
                    "mas o deslocamento não é aplicado às estimativas: as idades de início deste relatório não o "
                    "incluem (Tabela 13)."
                    if _ant["ativo"]
                    else "Antecipação desligada no YAML (`genes.C9orf72.antecipacao.ativo: false`): a idade de "
                    "início não é deslocada. A Tabela 13 explica por que o parâmetro vem desligado."
                )
                + txt_antecipacao
                + " A idade de início não é modelada como função do número de repetições: a literatura é "
                "contraditória e a medida no sangue não prediz o início (Tabela 13).",
            )
        )
    if uteis.empty:
        quase = perfil[(perfil.classe.isin(["vus", "conflitante", "intermediaria"])) & (perfil.dosagem.fillna(0) > 0)]
        extra = ""
        if len(quase):
            itens = "; ".join(
                f"{r.amostra}: {r.gene} {r.nome_curto or (str(r.posicao) + ' ' + r.ref + '>' + r.alt)} ({r.clnsig or r.classe})"
                for r in quase.itertuples()
            )
            extra = (
                f" Foram encontradas variantes que não sustentam atribuição de risco pela regra do TCC 4.2.2 (significado incerto, classificação "
                f"conflitante ou faixa intermediária): {itens}."
            )
        if descartados.empty:
            texto = (
                "Nenhum lócus de risco (classe patogênica/provavelmente patogênica) foi encontrado nos genes-alvo dos dois genitores. "
                "O risco de transmissão de variantes conhecidas é nulo neste recorte; o risco populacional de base não é modelado."
            )
        else:
            texto = (
                "Nenhum lócus de risco utilizável: os lóci de risco encontrados têm genótipo não determinado ou chamada reprovada no filtro de "
                "qualidade num dos genitores e foram descartados (TCC 4.3). O risco de transmissão dessas variantes não pode ser estimado sem "
                "um genótipo válido; o risco populacional de base não é modelado."
            )
        secoes.append(("Resultado", texto + extra + nota_descarte + nota_regra))
        rel = relatorio.escrever_relatorio(saida, f"Relatório do artefato — {rotulo or 'caso'}", secoes, tabelas, figs)
        relatorio.escrever_metadados(saida, data=_dt.datetime.now().isoformat(timespec="seconds"), loci=0, **meta_comum)
        return {
            "saida": saida,
            "relatorio": rel,
            "vetor": vetor,
            "res": None,
            "tabelas": tabelas,
            "figuras": figs,
            "indicadores": ind,
            "avisos_linhagem": avisos_linhagem,
            "fontes_linhagem": fontes_linhagem,
        }
    # Camada 2: Rede Bayesiana + Monte Carlo (motor principal + motor cruzado para a aderência)
    loci = loci_de_vetor(vetor, par, sexo=sexo)
    principal = simular_pymc if motor == "pymc" else simular_numpy
    cruzado = simular_numpy if motor == "pymc" else simular_pymc
    res = principal(loci, n=n, seed=seed)
    res_x = cruzado(loci, n=n, seed=seed)
    res.sexo = res_x.sexo = sexo
    resumo = res.resumo()
    comb = res.resumo_combinado()
    ader = avaliacao.aderencia(res if motor == "pymc" else res_x, res_x if motor == "pymc" else res)
    tabelas.append(
        relatorio.salvar_tabela(
            ader,
            saida / "tabelas",
            "tabela_02_aderencia",
            "Tabela 2 — Aderência teórica: probabilidades exatas vs Monte Carlo (PyMC e NumPy), erro padrão e qui-quadrado do genótipo do descendente",
        )
    )
    risco = resumo[
        [
            "gene",
            "variante",
            "heranca",
            "dosagem_mae",
            "dosagem_pai",
            "p_portador_exato",
            "p_portador_mc",
            "penetrancia_media",
            "penetrancia_q025",
            "penetrancia_q975",
            "p_manifesta_exato",
            "p_manifesta_mc",
            "p_manifesta_q025",
            "p_manifesta_q975",
            "idade_mediana_exata",
            "idade_mediana_mc",
            "idade_p10_mc",
            "idade_p90_mc",
        ]
    ].copy()
    risco.loc[len(risco)] = {
        "gene": "—",
        "variante": sobrevivencia.QUALQUER,
        "heranca": "independência",
        "dosagem_mae": "",
        "dosagem_pai": "",
        "p_portador_exato": comb["p_portador_qualquer_exato"],
        "p_portador_mc": comb["p_portador_qualquer_mc"],
        "penetrancia_media": np.nan,
        "penetrancia_q025": np.nan,
        "penetrancia_q975": np.nan,
        "p_manifesta_exato": comb["p_manifesta_qualquer_exato"],
        "p_manifesta_mc": comb["p_manifesta_qualquer_mc"],
        "p_manifesta_q025": comb["p_manifesta_qualquer_q025"],
        "p_manifesta_q975": comb["p_manifesta_qualquer_q975"],
        "idade_mediana_exata": np.nan,
        "idade_mediana_mc": comb["idade_mediana_primeiro_inicio"],
        "idade_p10_mc": np.nan,
        "idade_p90_mc": np.nan,
    }
    tabelas.append(
        relatorio.salvar_tabela(
            risco,
            saida / "tabelas",
            "tabela_03_risco_vitalicio",
            "Tabela 3 — Probabilidade de transmissão (portador), penetrância e risco vitalício de manifestação por lócus e combinado, com intervalo de credibilidade de 95% (incerteza da penetrância) e idade de início",
            nota_linhagem,
        )
    )

    # Camada 3: sobrevivência
    curvas = sobrevivencia.curvas_analiticas(res, horizonte)
    curvas.to_csv(saida / "curvas.csv", index=False)
    cond = sobrevivencia.tabela_risco_condicional(res, horizonte=horizonte)
    tabelas.append(
        relatorio.salvar_tabela(
            cond,
            saida / "tabelas",
            "tabela_04_risco_condicional",
            "Tabela 4 — Risco condicional à idade atual sem sintomas: P(portador | assintomático), risco nos próximos 10 e 20 anos e risco vitalício residual, com banda de 95%",
        )
    )
    km = sobrevivencia.tabela_km(res, horizonte)
    tabelas.append(
        relatorio.salvar_tabela(
            km,
            saida / "tabelas",
            "tabela_10_kaplan_meier",
            "Tabela 10 — Sobrevivência (assintomático) estimada por Kaplan-Meier na coorte simulada, com IC 95% (Greenwood); mediana não atingida quando o risco vitalício é inferior a 50%",
        )
    )
    rec = sobrevivencia.recuperacao_parametros(res, horizonte)
    tabelas.append(
        relatorio.salvar_tabela(
            rec,
            saida / "tabelas",
            "tabela_07_recuperacao_lifelines",
            "Tabela 7 — Recuperação dos parâmetros de entrada (π, λ, ρ) pelo ajustador de cura mista da Lifelines na coorte simulada de portadores",
        )
    )
    extra = ""
    if idade_atual is not None:
        res_c = res.condicionar_idade(idade_atual)
        kmc = sobrevivencia.risco_condicional_km(res, idade_atual, horizonte)
        tabelas.append(
            relatorio.salvar_tabela(
                kmc,
                saida / "tabelas",
                "tabela_04b_risco_condicional_km",
                f"Tabela 4b — Risco condicional não paramétrico (Kaplan-Meier) para um descendente assintomático aos {idade_atual:.0f} anos",
            )
        )
        extra = (
            f" Condicionando ao descendente assintomático aos {idade_atual:.0f} anos (rejeição de {_n(res.n - res_c.n)} sorteios), "
            f"P(portador de ≥ 1 lócus) passa de {_p(res.portador.any(axis=1).mean())} para {_p(res_c.portador.any(axis=1).mean())} e o risco vitalício residual é "
            f"{_p(res_c.manifesta_qualquer.mean())}."
        )

    # Figuras
    if figuras:
        figs.append(relatorio.figura_dag(loci, saida / "figuras" / "figura_01_dag.png"))
        figs.append(
            relatorio.figura_risco_temporal(
                curvas, res, saida / "figuras" / "figura_04_risco_temporal.png", horizonte, rotulo
            )
        )
        figs.append(relatorio.figura_aderencia(ader, saida / "figuras" / "figura_06_aderencia.png"))
        figs.append(relatorio.figura_hazard(curvas, saida / "figuras" / "figura_08_hazard.png"))
        figs.append(
            relatorio.figura_idade_inicio(
                {sexo or "—": res},
                saida / "figuras" / "figura_05_idade_inicio.png",
                legenda="Figura 5 — Distribuição simulada da idade de início entre os descendentes que manifestam, por lócus",
            )
        )

    # Texto do relatório
    def _transmissao(l, locus) -> str:
        """Como a variante chega ao descendente: dosagens do casal ou, na linhagem reconstruída, τ de cada linhagem."""
        if locus.linhagem_reconstruida:
            return (
                f"τ = {locus.tau_mae:g} pela linhagem materna ({locus.origem_mae}) e "
                f"{locus.tau_pai:g} pela paterna ({locus.origem_pai})"
            )
        return f"dosagens mãe/pai {l.dosagem_mae}/{l.dosagem_pai}"

    linhas = [
        f"- **{l.variante}** ({l.heranca}; {_transmissao(l, locus)}): P(portador) = {_p(l.p_portador_exato)} (MC {_p(l.p_portador_mc)}); "
        f"penetrância média {_p(l.penetrancia_media)} [{_p(l.penetrancia_q025)}–{_p(l.penetrancia_q975)}]; risco vitalício {_p(l.p_manifesta_exato)} "
        f"[{_p(l.p_manifesta_q025)}–{_p(l.p_manifesta_q975)}]; idade mediana de início {l.idade_mediana_exata:.1f} anos (p10–p90 MC: {_faixa_idade(l.idade_p10_mc, l.idade_p90_mc)})."
        for (_, l), locus in zip(resumo.iterrows(), loci)
    ]
    _primeiro = comb["idade_mediana_primeiro_inicio"]
    linhas.append(
        f"- **Combinado (qualquer lócus, independência)**: P(portador de ≥ 1) = {_p(comb['p_portador_qualquer_exato'])}; risco vitalício {_p(comb['p_manifesta_qualquer_exato'])} "
        f"[{_p(comb['p_manifesta_qualquer_q025'])}–{_p(comb['p_manifesta_qualquer_q975'])}]; idade mediana do primeiro início "
        + (f"{_primeiro:.1f} anos." if np.isfinite(_primeiro) else "não estimada (nenhuma manifestação simulada).")
    )
    secoes.append(("Resultado", "\n".join(linhas) + extra + nota_descarte + nota_regra))
    desvio_max = float(np.nanmax(ader[["desvio_manifesta_pymc_em_ep", "desvio_manifesta_numpy_em_ep"]].values))
    # o modelo de cura mista só é ajustado com ≥ 10 eventos e ≥ 1 censura por lócus (sobrevivencia.ajustar_mistura_cura):
    # com N pequeno a Lifelines pode não ajustar nenhum lócus e a coluna erro_rel_pi não existe
    erro_pi = (
        float(rec["erro_rel_pi"].max())
        if "erro_rel_pi" in rec.columns and rec["erro_rel_pi"].notna().any()
        else float("nan")
    )
    txt_rec = (
        f"erro relativo máximo em π = {erro_pi:.1%}"
        if np.isfinite(erro_pi)
        else "modelo de cura mista não ajustado em nenhum lócus (menos de 10 eventos ou nenhuma censura na coorte de portadores; aumente N)"
    )
    secoes.append(
        (
            "Verificações",
            f"Aderência: maior desvio entre Monte Carlo e valor exato = {desvio_max:.2f} erros padrão (limite usual: 4). "
            f"Coerência: risco vitalício por Kaplan-Meier = {', '.join(f'{r.unidade}: {_p(r.risco_vitalicio_km)}' for r in km.itertuples())}. "
            f"Recuperação Lifelines: {txt_rec}. Tempo: {time.perf_counter() - t_ini:.1f} s no total "
            f"({motor}: {res.tempo_s:.2f} s; motor cruzado: {res_x.tempo_s:.2f} s).",
        )
    )
    provis = [g.nome for g in par.genes.values() if g.pen_confirmar or g.inicio_confirmar]
    # variante que a estimativa de penetrância do gene não cobre (YAML `penetrancia_excecoes`) → limitação declarada.
    # Casa pelo nome da proteína (ClinVar) ou pelo rs (tabela curada, que usa nome curto do tipo "D90A (p.D91A)").
    excecoes = []
    for _, l in uteis.iterrows():
        for exc in par.genes[l.gene].extras.get("penetrancia_excecoes") or []:
            variante, rs = str(exc.get("variante") or ""), str(exc.get("rs") or "")
            if (variante and variante in str(l.variante)) or (rs and rs == str(l.rs)):
                excecoes.append(
                    f"{l.gene} {l.variante}: {exc.get('nota', '')} (confirmar: {str(exc.get('confirmar', True)).lower()})"
                )
    secoes.append(
        (
            "Delimitação da personalização",
            "\n".join(f"- {t}" for t in DELIMITACAO_PERSONALIZACAO),
        )
    )
    secoes.append(
        (
            "Limitações desta execução",
            f"Parâmetros provisórios (confirmar: true) em: {', '.join(provis) or 'nenhum'}. Independência entre lóci; sem fatores modificadores; "
            "penetrância populacional de coortes europeias/norte-americanas; dados sintéticos."
            + (" Aproximação de penetrância: " + "; ".join(excecoes) + "." if excecoes else ""),
        )
    )
    rel = relatorio.escrever_relatorio(saida, f"Relatório do artefato — {rotulo or 'caso'}", secoes, tabelas, figs)
    relatorio.escrever_metadados(
        saida,
        data=_dt.datetime.now().isoformat(timespec="seconds"),
        horizonte=horizonte,
        tabela_variantes=str(tabela_variantes or anotacao.CAMINHO_TABELA),
        loci=[l.rotulo for l in loci],
        tempo_total_s=round(time.perf_counter() - t_ini, 2),
        **meta_comum,
    )
    return {
        "saida": saida,
        "relatorio": rel,
        "vetor": vetor,
        "loci": loci,
        "res": res,
        "res_cruzado": res_x,
        "resumo": resumo,
        "combinado": comb,
        "aderencia": ader,
        "curvas": curvas,
        "tabelas": tabelas,
        "figuras": figs,
        "indicadores": ind,
        "avisos_linhagem": avisos_linhagem,
        "fontes_linhagem": fontes_linhagem,
    }


def avaliar(
    dir_cenarios,
    saida,
    numeros=None,
    ns=(1_000, 10_000, 100_000),
    repeticoes: int = 30,
    seed: int = 1000,
    sexo: str = "F",
    n_coerencia: int = 10_000,
    config=None,
    base_clinvar=None,
) -> dict:
    """Avaliação transversal dos cenários: estabilidade, tempo, coerência, calibração e sensibilidade (Tabelas 5 a 9).
    Cenários sem lócus de risco na base de anotação usada (ex.: variante com classificação conflitante no ClinVar) são pulados e listados.
    """
    saida = Path(saida)
    removidos = _limpar_saida(saida, ARTEFATOS_AVALIACAO)
    (saida / "tabelas").mkdir(parents=True, exist_ok=True)
    (saida / "figuras").mkdir(exist_ok=True)
    par = carregar_parametros(config)
    dir_cenarios = Path(dir_cenarios)
    numeros = numeros or [c.numero for c in cenarios.CENARIOS]
    tabela = anotacao.tabela_anotacao(base_real=base_clinvar, regra=anotacao.regra_conflitante_padrao(config))
    regioes = ingestao.carregar_regioes()
    brutos, resumos, tempos, coer, sens, recs, pulados = [], [], [], [], [], [], []
    for num in numeros:
        c = cenarios.cenario_por_numero(num)
        mae = anotacao.anotar(
            ingestao.ler_vcf(dir_cenarios / f"cenario_{num}_mae.vcf", regioes, par.filtro_qualidade),
            tabela,
            par.limiar_repeticoes,
        )
        pai = anotacao.anotar(
            ingestao.ler_vcf(dir_cenarios / f"cenario_{num}_pai.vcf", regioes, par.filtro_qualidade),
            tabela,
            par.limiar_repeticoes,
        )
        vetor = genotipo.vetor_dosagem(mae, pai, par, laudo_c9orf72=c.laudo_c9orf72, tabela=tabela)
        if vetor[~vetor.descartado].empty:
            pulados.append(num)
            continue
        loci = loci_de_vetor(vetor, par, sexo=sexo)
        rot = f"cenário {num}"
        bruto, resumo = avaliacao.estabilidade(loci, ns=ns, repeticoes=repeticoes, seed_inicial=seed)
        bruto.insert(0, "cenario", rot)
        resumo.insert(0, "cenario", rot)
        brutos.append(bruto)
        resumos.append(resumo)
        t = avaliacao.tempos(loci, ns=ns)
        t.insert(0, "cenario", rot)
        tempos.append(t)
        res = simular_pymc(loci, n=n_coerencia, seed=seed)
        co = avaliacao.coerencia(res, par.horizonte_anos)
        co.insert(0, "cenario", rot)
        coer.append(co)
        s = avaliacao.sensibilidade(vetor, par, sexo, n=n_coerencia, seed=seed)
        s.insert(0, "cenario", rot)
        sens.append(s)
    bruto = pd.concat(brutos, ignore_index=True)
    bruto.to_csv(saida / "estabilidade_execucoes.csv", index=False)
    resumo = pd.concat(resumos, ignore_index=True)
    cols_res = [
        "cenario",
        "motor",
        "n",
        "repeticoes",
        "p_manifesta_qualquer_exato",
        "p_manifesta_qualquer_media",
        "p_manifesta_qualquer_dp",
        "ep_teorico",
        "razao_dp_ep",
        "idade_mediana_media",
        "idade_mediana_dp",
        "tempo_medio_s",
    ]
    tabelas = [
        relatorio.salvar_tabela(
            resumo[cols_res],
            saida / "tabelas",
            "tabela_05_estabilidade",
            f"Tabela 5 — Estabilidade numérica: média e desvio padrão de P(manifestação) e da idade mediana entre {repeticoes} execuções com sementes distintas, por N, vs erro padrão teórico √(p(1−p)/N)",
            "DP/EP próximo de 1 indica que a variabilidade entre execuções é a esperada para o Monte Carlo; o DP cai por ≈√10 a cada década de N.",
        ),
        relatorio.salvar_tabela(
            par.tabela_calibracao(),
            saida / "tabelas",
            "tabela_06_calibracao",
            "Tabela 6 — Calibração das priors Beta de penetrância e das distribuições de idade de início a partir da literatura (docs/02, §2)",
            "valor_provisorio = sim: parâmetro marcado com confirmar: true no YAML, a validar pela autora.",
        ),
        relatorio.salvar_tabela(
            pd.concat(coer, ignore_index=True),
            saida / "tabelas",
            "tabela_07_coerencia",
            "Tabela 7 — Coerência das curvas: F(∞) exato vs Kaplan-Meier, medianas de início (exata vs Weibull da Lifelines), parâmetros recuperados pelo modelo de cura mista e idade do pico de h(t) por lócus e para o risco combinado",
            "A faixa de incidência populacional 60–75 anos (FELDMAN et al., 2022) é comparada só com o pico do risco combinado (linha 'qualquer lócus'); "
            "o pico de cada variante é propriedade da sua distribuição de início e não é critério de aprovação.",
        ),
        relatorio.salvar_tabela(
            pd.concat(tempos, ignore_index=True),
            saida / "tabelas",
            "tabela_08_tempos",
            "Tabela 8 — Tempo de processamento por motor (PyMC e NumPy) e por N, em segundos (média de execuções sucessivas)",
        ),
        relatorio.salvar_tabela(
            pd.concat(sens, ignore_index=True),
            saida / "tabelas",
            "tabela_09_sensibilidade",
            "Tabela 9 — Análise de sensibilidade: risco vitalício e idade mediana sob a calibração pela literatura, sob os parâmetros do exemplo do orientador e sob penetrância de coorte familiar para o C9orf72",
        ),
    ]
    figs = [
        relatorio.figura_priors(par, saida / "figuras" / "figura_02_priors.png"),
        relatorio.figura_curvas_inicio(par, saida / "figuras" / "figura_03_curvas_inicio.png"),
        relatorio.figura_estabilidade(resumo, saida / "figuras" / "figura_07_estabilidade.png"),
    ]
    tt = pd.concat(tempos)
    fontes = tabela.attrs.get("fontes", {})
    co_all = pd.concat(coer, ignore_index=True)
    comb = co_all[co_all.variante == sobrevivencia.QUALQUER]
    picos = "; ".join(f"{r.cenario}: {r.idade_pico_hazard:.1f} anos" for r in comb.itertuples())
    n_faixa = int(comb.pico_combinado_na_faixa_60_75.astype(bool).sum())
    secoes = [
        (
            "Configuração",
            f"Cenários {[n for n in numeros if n not in pulados]}; N ∈ {list(ns)}; {repeticoes} repetições por N; seed inicial {seed}; sexo do descendente {sexo}; "
            f"coerência e sensibilidade com N = {_n(n_coerencia)}. Base de anotação: {fontes.get('base_real') or 'tabela curada'}."
            + (f" Cenários sem lócus de risco nesta base (pulados): {pulados}." if pulados else ""),
        ),
        (
            "Leitura",
            f"Razão DP/EP média = {resumo.razao_dp_ep.mean():.2f}. Idade do pico de h(t) do risco combinado por cenário: {picos}; "
            f"{n_faixa} de {len(comb)} dentro da faixa de incidência populacional 60–75 anos (FELDMAN et al., 2022), que é referência e não critério de "
            f"aprovação: variantes de início precoce (SOD1 p.Ala5Val, FUS) têm pico antes dela. "
            f"Tempo médio PyMC para N = {_n(max(ns))}: {tt[(tt.motor == 'pymc') & (tt.n == max(ns))].tempo_medio_s.mean():.2f} s; NumPy: {tt[(tt.motor == 'numpy') & (tt.n == max(ns))].tempo_medio_s.mean():.3f} s.",
        ),
    ]
    rel = relatorio.escrever_relatorio(saida, "Avaliação do artefato (TCC 4.5)", secoes, tabelas, figs)
    relatorio.escrever_metadados(
        saida,
        data=_dt.datetime.now().isoformat(timespec="seconds"),
        seed=seed,
        ns=list(ns),
        repeticoes=repeticoes,
        sexo=sexo,
        cenarios=numeros,
        cenarios_pulados=pulados,
        base_anotacao=fontes,
        saida_limpa=removidos,
    )
    return {
        "saida": saida,
        "relatorio": rel,
        "estabilidade": resumo,
        "tempos": pd.concat(tempos),
        "coerencia": pd.concat(coer),
        "sensibilidade": pd.concat(sens),
        "tabelas": tabelas,
        "figuras": figs,
        "pulados": pulados,
    }


def tudo(
    saida,
    seed: int = 42,
    n: int = 10_000,
    ns=(1_000, 10_000, 100_000),
    repeticoes: int = 30,
    motor: str = "pymc",
    config=None,
    idade_atual: float | None = 30.0,
    base_clinvar=None,
) -> dict:
    """Gera os cenários, executa cada um para os dois sexos (com o laudo do C9orf72 de cada cenário), avalia, roda a
    validação estatística e a comparação com o modelo de Cox (cenário 3) e escreve o índice `README.md` em `saida`."""
    saida = Path(saida)
    _limpar_saida(saida, ARTEFATOS_TUDO)
    t0 = time.perf_counter()
    tab = cenarios.gerar_cenarios(saida / "sinteticos", seed=2026)
    consolidado, indice, sem_locus = [], [], []
    for c in cenarios.CENARIOS:
        linha = tab[tab.numero == c.numero].iloc[0]
        por_sexo = {}
        for sexo in ("F", "M"):
            r = executar(
                linha.vcf_mae,
                linha.vcf_pai,
                saida / "cenarios" / f"cenario_{c.numero}_{sexo}",
                sexo=sexo,
                idade_atual=idade_atual,
                n=n,
                seed=seed,
                motor=motor,
                config=config,
                rotulo=f"Cenário {c.numero} ({sexo}): {c.descricao}",
                laudo_c9orf72=c.laudo_c9orf72,
                base_clinvar=base_clinvar,
            )
            indice.append(
                f"- Cenário {c.numero}, sexo {sexo}: [`cenarios/cenario_{c.numero}_{sexo}/relatorio.md`](cenarios/cenario_{c.numero}_{sexo}/relatorio.md)"
            )
            if r["res"] is None:
                sem_locus.append(f"cenário {c.numero} ({sexo})")
                continue
            por_sexo[sexo] = r
            for _, l in r["resumo"].iterrows():
                consolidado.append(
                    {
                        "cenario": c.numero,
                        "descricao": c.descricao,
                        "sexo": sexo,
                        "variante": l.variante,
                        "heranca": l.heranca,
                        "p_portador": l.p_portador_exato,
                        "p_manifesta": l.p_manifesta_exato,
                        "ic95": f"{l.p_manifesta_q025:.3f}–{l.p_manifesta_q975:.3f}",
                        "idade_mediana": l.idade_mediana_exata,
                    }
                )
            cb = r["combinado"]
            consolidado.append(
                {
                    "cenario": c.numero,
                    "descricao": c.descricao,
                    "sexo": sexo,
                    "variante": sobrevivencia.QUALQUER,
                    "heranca": "independência",
                    "p_portador": cb["p_portador_qualquer_exato"],
                    "p_manifesta": cb["p_manifesta_qualquer_exato"],
                    "ic95": f"{cb['p_manifesta_qualquer_q025']:.3f}–{cb['p_manifesta_qualquer_q975']:.3f}",
                    "idade_mediana": cb["idade_mediana_primeiro_inicio"],
                }
            )
        if por_sexo:
            relatorio.figura_idade_inicio(
                {s: r["res"] for s, r in por_sexo.items()},
                saida / "cenarios" / f"figura_05_idade_inicio_cenario_{c.numero}.png",
            )
    cons = pd.DataFrame(consolidado)
    tabela3 = relatorio.salvar_tabela(
        cons,
        saida / "tabelas",
        "tabela_03_consolidada",
        "Tabela 3 (consolidada) — Probabilidade de transmissão, risco vitalício de manifestação (IC 95%) e idade mediana de início por cenário, lócus e sexo do descendente",
    )
    av = avaliar(
        saida / "sinteticos",
        saida / "avaliacao",
        ns=ns,
        repeticoes=repeticoes,
        seed=seed + 958,
        config=config,
        n_coerencia=n,
        base_clinvar=base_clinvar,
    )
    # Validação estatística e modelo de Cox como comparação, com os mesmos padrões da linha de comando. O Cox usa o
    # cenário 3, que tem dois lóci: com um só lócus a razão de riscos não é estimável (ver `cox.py`).
    val = validar(saida / "validacao", config=config)
    c3, linha3 = cenarios.cenario_por_numero(3), tab[tab.numero == 3].iloc[0]
    cox_c3 = comparar_cox(
        linha3.vcf_mae,
        linha3.vcf_pai,
        saida / "cox",
        seed=seed,
        config=config,
        laudo_c9orf72=c3.laudo_c9orf72,
        base_clinvar=base_clinvar,
    )
    fontes = anotacao.tabela_anotacao(
        base_real=base_clinvar, regra=anotacao.regra_conflitante_padrao(config)
    ).attrs.get("fontes", {})
    com_figura = [
        c for c in cenarios.CENARIOS if (saida / "cenarios" / f"figura_05_idade_inicio_cenario_{c.numero}.png").exists()
    ]
    linhas = [
        f"# Resultados do artefato ela_preditivo v{__version__}",
        "",
        f"> {AVISO_LEGAL}",
        "",
        f"Gerado em {_dt.datetime.now():%d/%m/%Y %H:%M} com seed {seed}, N = {_n(n)} por execução, avaliação com N ∈ {list(ns)} × {repeticoes} repetições. Tempo total: {time.perf_counter() - t0:.0f} s.",
        "",
        f"Base de anotação: {fontes.get('base_real') or 'tabela curada'}"
        + (
            f" ({fontes.get('n_real')} variantes do ClinVar dos quatro genes + {fontes.get('n_curada_extra')} da tabela curada)."
            if fontes.get("base_real")
            else "."
        ),
        "A expansão do C9orf72 entra pelo laudo laboratorial de cada cenário (TCC 4.2.1), não pelo VCF.",
        "",
        *(
            [f"Sem lócus de risco nesta base de anotação (relatório explica o motivo): {', '.join(sem_locus)}.", ""]
            if sem_locus
            else []
        ),
        "## Relatórios por cenário",
        "",
        *indice,
        "",
        "## Avaliação transversal",
        "",
        "- [`avaliacao/relatorio.md`](avaliacao/relatorio.md) (Tabelas 5 a 9; Figuras 2, 3 e 7)",
        "",
        "## Validação estatística",
        "",
        "- [`validacao/relatorio.md`](validacao/relatorio.md) (Tabelas V1 a V8; Figuras V1 a V5)",
        "",
        "## Modelo de Cox como comparação",
        "",
        "- [`cox/relatorio.md`](cox/relatorio.md) (cenário 3; Tabelas C1 a C4; Figura C1)",
        "",
        "## Tabela consolidada",
        "",
        Path(tabela3["md"]).read_text(encoding="utf-8"),
        "",
        "## Figuras de idade de início por sexo",
        "",
        *[f"![Cenário {c.numero}](cenarios/figura_05_idade_inicio_cenario_{c.numero}.png)" for c in com_figura],
        "",
    ]
    (saida / "README.md").write_text("\n".join(linhas), encoding="utf-8")
    return {
        "saida": saida,
        "consolidado": cons,
        "avaliacao": av,
        "validacao": val,
        "cox": cox_c3,
        "sem_locus": sem_locus,
    }


# ---------------------------------------------------------------------------
# Validação estatística (módulo validacao.py) — função aditiva: não altera `executar`, `avaliar` nem `tudo`
# ---------------------------------------------------------------------------
ARTEFATOS_VALIDACAO = ("tabelas", "figuras", "relatorio.md", "metadados.json", "coorte_validacao.csv")


def validar(
    saida,
    n: int = 20_000,
    sexo: str | None = "F",
    seed: int = 20261123,
    repeticoes_cobertura: int = 2_000,
    repeticoes_robustez: int = 300,
    taus=(50.0, 60.0, 70.0, 90.0),
    config=None,
    figuras: bool = True,
) -> dict:
    """Validação estatística sobre coorte sintética de famílias com verdade conhecida.

    Grava Tabelas V1 a V8 e Figuras V1 a V5 em `saida`, além do relatório e dos metadados. Complementa
    `avaliar` (Tabelas 5 a 9), que trata de aderência, estabilidade, coerência, tempo e sensibilidade a
    conjuntos de parâmetros.
    """
    from . import validacao

    t_ini = time.perf_counter()
    saida = Path(saida)
    removidos = _limpar_saida(saida, ARTEFATOS_VALIDACAO)
    (saida / "tabelas").mkdir(parents=True, exist_ok=True)
    (saida / "figuras").mkdir(exist_ok=True)
    par = carregar_parametros(config)

    r = validacao.validar(
        par,
        n=n,
        sexo=sexo,
        seed=seed,
        repeticoes_cobertura=repeticoes_cobertura,
        repeticoes_robustez=repeticoes_robustez,
        taus=taus,
    )
    coorte = r["coorte"]
    coorte.dados.to_csv(saida / "coorte_validacao.csv", index=False)
    # nota da Tabela V5b escrita a partir do diagnóstico de cada linha, e não de uma tendência suposta
    por_n = r["cobertura"]["cobertura_por_n"]
    fora = por_n[~por_n.diagnostico.str.startswith("compatível")]
    nota_v5b = (
        "Nesta execução as coberturas obtidas com os N avaliados são todas compatíveis com 95 %: a diferença entre "
        "eles não se distingue do erro de Monte Carlo da própria cobertura."
        if fora.empty
        else "Nesta execução ficaram fora de 2 erros padrão: "
        + "; ".join(
            f"N = {_n(l.n_sorteios_da_banda)} ({l.cobertura_observada:.1%}, {l.diagnostico})" for l in fora.itertuples()
        )
        + "."
    )

    tabelas = [
        relatorio.salvar_tabela(
            r["brier"],
            saida / "tabelas",
            "tabela_v1_brier",
            "Tabela V1 — Calibração: Brier Score com censura tratada por IPCW, por horizonte de idade, contra o "
            "modelo nulo (predição constante) e erro médio de calibração entre as faixas",
            "escore_de_habilidade_ipa = 1 − BS/BS_nulo: fração do erro quadrático que a personalização elimina em "
            "relação a não personalizar nada. Brier menor é melhor; IPA maior é melhor.",
        ),
        relatorio.salvar_tabela(
            r["curva_calibracao"],
            saida / "tabelas",
            "tabela_v2_curva_calibracao",
            "Tabela V2 — Curva de calibração: risco predito médio por faixa vs frequência observada na coorte "
            "sintética, estimada por Kaplan-Meier com IC 95 % (Greenwood)",
            "Calibração responde se 20 % predito corresponde a 20 % observado; não mede ordenação de risco, que é "
            "a discriminação da Tabela V3. O risco predito depende só da configuração familiar, de modo que cada "
            "faixa reúne os descendentes de uma configuração (coluna `configuracoes`).",
        ),
        relatorio.salvar_tabela(
            pd.concat([r["discriminacao_global"], r["discriminacao_landmark"]], ignore_index=True),
            saida / "tabelas",
            "tabela_v3_discriminacao",
            "Tabela V3 — Discriminação: C-index de Harrell e AUC dependente do tempo (IPCW) em janelas de 10 e 20 "
            "anos a partir de cada idade de referência",
            "A AUC de 10 e 20 anos usa desenho de landmark (só descendentes sem evento na idade de referência, "
            "risco predito condicional a essa idade): medir em t = 10 ou 20 anos de idade seria degenerado, "
            "porque praticamente não há início de ELA antes dos 30 anos.",
        ),
        relatorio.salvar_tabela(
            r["erro_idade"],
            saida / "tabelas",
            "tabela_v4_erro_idade_inicio",
            "Tabela V4 — Erro de predição da idade de início por gene: erro absoluto médio (MAE), erro mediano, "
            "viés e RMSE entre a idade predita pelo modelo e a verdadeira da simulação",
            "Quem não manifesta (curados do modelo de cura mista) e quem foi censurado antes do início não recebem "
            "idade predita e ficam fora do MAE; as contagens estão nas colunas de exclusão. As colunas "
            "*_sem_selecao_por_censura repetem a conta sobre todos os que realmente manifestam, isolando o erro do "
            "modelo do viés que a censura introduz ao cortar os inícios tardios.",
        ),
        relatorio.salvar_tabela(
            r["cobertura"]["resumo"],
            saida / "tabelas",
            "tabela_v5_cobertura",
            "Tabela V5 — Cobertura observada dos intervalos de 95 %, separando intervalo de credibilidade do "
            "parâmetro, banda pontual da curva F(t) e intervalo amostral de Monte Carlo",
            "Os três objetos não se confundem: o primeiro cobre a penetrância verdadeira sorteada da prior "
            "publicada; o segundo é pontual em cada idade (não é banda simultânea da curva inteira); o terceiro "
            "mede o amostrador, com a penetrância fixa.",
        ),
        relatorio.salvar_tabela(
            r["cobertura"]["cobertura_por_n"],
            saida / "tabelas",
            "tabela_v5b_cobertura_por_n",
            "Tabela V5b — Cobertura do intervalo de credibilidade de 95 % em função do número de sorteios usados "
            "para estimar seus percentis",
            "A banda publicada é ela própria estimada por Monte Carlo, pelos percentis 2,5 e 97,5 de N sorteios; com N "
            "na casa das centenas esses percentis ficam imprecisos e a cobertura cai. " + nota_v5b,
        ),
        relatorio.salvar_tabela(
            r["divergencia"],
            saida / "tabelas",
            "tabela_v6_divergencia_curvas",
            "Tabela V6 — Divergência entre as curvas F(t) estimadas na coorte sintética e as curvas teóricas: "
            "distância de Kolmogorov–Smirnov (supremo), área L1 entre as curvas e distância de Wasserstein-1 da "
            "idade de início",
            "ks_sup_dif_F está na escala do risco (0,01 = um ponto percentual de discrepância máxima). "
            "wasserstein_anos está em anos (1,0 = um ano de deslocamento médio da distribuição de início). "
            "valor_p_ks é o teste de aderência de uma amostra das idades simuladas contra G(t) teórica.",
        ),
        relatorio.salvar_tabela(
            r["robustez"],
            saida / "tabelas",
            "tabela_v7_robustez_entrada",
            "Tabela V7 — Robustez a erros simulados de identificação de variantes: efeito de falsos negativos e "
            "falsos positivos sobre o risco vitalício estimado",
            "Erros injetados de propósito no vetor de dosagens para medir sensibilidade; não são erros observados "
            "em arquivos de pacientes.",
        ),
        relatorio.salvar_tabela(
            r["tornado"],
            saida / "tabelas",
            "tabela_v8_tornado",
            "Tabela V8 — Análise de sensibilidade em tornado: amplitude do risco vitalício combinado quando cada "
            "parâmetro percorre a faixa publicada para ele",
            "As faixas vêm das fontes já registradas em config/parametros_literatura.yaml (IC 95 % da penetrância, "
            "conjuntos alternativos e efeito do sexo); nenhuma variação arbitrária do tipo ±10 % foi usada.",
        ),
    ]

    figs = []
    if figuras:
        from . import validacao as _v

        figs = [
            _v.figura_calibracao(r["curva_calibracao"], saida / "figuras" / "figura_v1_calibracao.png"),
            _v.figura_tornado(r["tornado"], saida / "figuras" / "figura_v2_tornado.png"),
            _v.figura_robustez(r["robustez"], saida / "figuras" / "figura_v3_robustez.png"),
            _v.figura_cobertura(r["cobertura"], saida / "figuras" / "figura_v4_cobertura.png"),
            _v.figura_divergencia(coorte, saida / "figuras" / "figura_v5_divergencia.png"),
        ]

    bs = r["brier"]
    disc = r["discriminacao_landmark"]
    auc = disc[disc.metrica.str.startswith("AUC")]
    cob = r["cobertura"]["resumo"]
    rob = r["robustez"]
    pior_fn = rob[(rob.taxa_falso_positivo == 0) & (rob.taxa_falso_negativo == rob.taxa_falso_negativo.max())].iloc[0]
    pior_fp = rob[(rob.taxa_falso_negativo == 0) & (rob.taxa_falso_positivo == rob.taxa_falso_positivo.max())].iloc[0]
    secoes = [
        (
            "Desenho do experimento",
            f"Coorte sintética de {_n(n)} descendentes, sorteados entre as configurações familiares do TCC (4.5) mais "
            f"uma família sem variante de risco; sexo do descendente {sexo or 'não informado'}; seed {seed}; "
            f"horizonte de {par.horizonte_anos:.0f} anos; censura à direita pela idade da última avaliação "
            f"(uniforme em {validacao.CENSURA_PADRAO[0]:.0f}–{validacao.CENSURA_PADRAO[1]:.0f} anos). "
            "A verdade de cada descendente (genótipo, manifestação e idade de início) vem da simulação com a "
            "penetrância publicada; a predição do modelo usa apenas as dosagens parentais, como na tela. "
            "Composição da coorte, distribuição da censura e número de réplicas são escolhas de desenho deste "
            "experimento de validação, não parâmetros biológicos; penetrâncias, curvas de início, efeito do sexo e "
            "limiares continuam vindo de `config/parametros_literatura.yaml`.",
        ),
        (
            "Calibração",
            f"Brier Score no horizonte de {bs.tau.max():.0f} anos: {bs.brier.iloc[-1]:.4f} contra "
            f"{bs.brier_modelo_nulo.iloc[-1]:.4f} do modelo nulo (escore de habilidade "
            f"{bs.escore_de_habilidade_ipa.iloc[-1]:.1%}). Erro máximo de calibração entre as faixas: "
            f"{bs.erro_max_calibracao.max():.4f} em probabilidade. Calibração não é discriminação: aqui se verifica "
            "se a probabilidade predita corresponde à frequência observada, não se o modelo ordena corretamente "
            "quem adoece antes.",
        ),
        (
            "Discriminação",
            f"C-index de Harrell na coorte completa: {r['discriminacao_global'].valor.iloc[0]:.4f}. "
            f"AUC dependente do tempo: {', '.join(f'{x.valor:.3f} ({x.janela_anos:.0f} anos a partir dos {x.idade_referencia:.0f})' for x in auc.itertuples())}. "
            "O escore de risco varia apenas com a configuração genotípica dos pais — o modelo não usa ancestralidade "
            "nem histórico familiar —, então a discriminação possível é a que essa informação permite.",
        ),
        (
            "Cobertura dos intervalos",
            "; ".join(f"{c.objeto}: {c.cobertura_observada:.1%} ({c.diagnostico})" for c in cob.itertuples()) + ".",
        ),
        (
            "Robustez a erros de entrada",
            f"Com {pior_fn.taxa_falso_negativo:.0%} de falsos negativos e nenhum falso positivo, o risco vitalício "
            f"estimado passa de {pior_fn.risco_vitalicio_sem_erro:.1%} para {pior_fn.risco_vitalicio_medio:.1%} "
            f"({pior_fn.variacao_relativa:+.1%}); com {pior_fp.taxa_falso_positivo:.0%} de falsos positivos e nenhum "
            f"falso negativo, vai para {pior_fp.risco_vitalicio_medio:.1%} ({pior_fp.variacao_relativa:+.1%}). "
            "Deixar de identificar uma variante que existe pesa mais do que atribuir uma que não existe, porque o "
            "risco combinado é dominado pelo lócus de maior penetrância. "
            f"No tornado, o parâmetro de maior efeito é {r['tornado'].parametro.iloc[0]} "
            f"(amplitude de {r['tornado'].amplitude.iloc[0]:.1%} no risco combinado).",
        ),
        (
            "Limitações desta validação",
            "A coorte é sintética e o modelo está corretamente especificado por construção (os dados são gerados "
            "pelo mesmo modelo que faz a predição): estes números verificam a implementação e a propagação da "
            "incerteza, não a validade externa do modelo em pacientes reais. A calibração observada não transfere "
            "para uma população em que a penetrância publicada esteja errada, nem para populações sem coortes de "
            "referência (ver Limitações do README).",
        ),
    ]
    rel = relatorio.escrever_relatorio(saida, "Validação estatística do artefato", secoes, tabelas, figs)
    relatorio.escrever_metadados(
        saida,
        data=_dt.datetime.now().isoformat(timespec="seconds"),
        n=n,
        sexo=sexo,
        seed=seed,
        taus=list(taus),
        repeticoes_cobertura=repeticoes_cobertura,
        repeticoes_robustez=repeticoes_robustez,
        configuracoes=[c[0] for c in validacao.CONFIGURACOES_TCC],
        censura_anos=list(validacao.CENSURA_PADRAO),
        parametros=str(par.caminho),
        versao_parametros=par.versao,
        tempo_total_s=round(time.perf_counter() - t_ini, 2),
        saida_limpa=removidos,
    )
    return {"saida": saida, "relatorio": rel, "tabelas": tabelas, "figuras": figs, **r}


# ---------------------------------------------------------------------------
# Modelo de Cox como comparação (módulo cox.py) — função aditiva
# ---------------------------------------------------------------------------
ARTEFATOS_COX = ("tabelas", "figuras", "relatorio.md", "metadados.json", "curvas_comparacao.csv")


def comparar_cox(
    vcf_mae,
    vcf_pai,
    saida,
    sexo: str | None = "F",
    n: int = 30_000,
    seed: int = 42,
    config=None,
    tabela_variantes=None,
    horizonte: float | None = None,
    laudo_c9orf72: dict | None = None,
    base_clinvar=None,
    figuras: bool = True,
) -> dict:
    """Ajusta o modelo de Cox na coorte sintética do casal e compara com o modelo de cura mista.

    A camada 1 (ingestão, anotação, vetor de dosagens) e a camada 2 (Monte Carlo) são as mesmas de `executar`:
    aqui só se encadeiam as funções existentes e se acrescenta a comparação. O modelo de cura mista continua
    sendo o do artefato; o Cox entra como termo de comparação.
    """
    from . import cox as _cox

    t_ini = time.perf_counter()
    saida = Path(saida)
    removidos = _limpar_saida(saida, ARTEFATOS_COX)
    (saida / "tabelas").mkdir(parents=True, exist_ok=True)
    (saida / "figuras").mkdir(exist_ok=True)
    par = carregar_parametros(config)
    horizonte = float(horizonte or par.horizonte_anos)
    regioes = ingestao.carregar_regioes()
    tabela = anotacao.tabela_anotacao(
        base_real=base_clinvar, curada=tabela_variantes, regra=anotacao.regra_conflitante_padrao(config)
    )
    laudo = {k: v for k, v in (laudo_c9orf72 or {}).items() if v is not None}

    mae = anotacao.anotar(ingestao.ler_vcf(vcf_mae, regioes, par.filtro_qualidade), tabela, par.limiar_repeticoes)
    pai = anotacao.anotar(ingestao.ler_vcf(vcf_pai, regioes, par.filtro_qualidade), tabela, par.limiar_repeticoes)
    vetor = genotipo.vetor_dosagem(mae, pai, par, laudo_c9orf72=laudo, tabela=tabela)
    if vetor[~vetor.descartado].empty:
        raise ValueError(
            "nenhum lócus de risco utilizável nos dois VCFs: sem variação genotípica não há coorte em que ajustar "
            "o modelo de Cox"
        )
    loci = loci_de_vetor(vetor, par, sexo=sexo)
    res = simular_numpy(loci, n=n, seed=seed)
    res.sexo = sexo

    comp = _cox.comparar(res, horizonte=horizonte)
    comp["curvas"].to_csv(saida / "curvas_comparacao.csv", index=False)

    tabelas = [
        relatorio.salvar_tabela(
            comp["coeficientes"],
            saida / "tabelas",
            "tabela_c1_cox_coeficientes",
            "Tabela C1 — Modelo de Cox ajustado na coorte sintética: coeficientes, razão de riscos (HR) e IC 95 % "
            "por dosagem alélica do descendente",
            "A razão de riscos é relativa: diz quanto o risco instantâneo muda por cópia do alelo, não qual é o "
            "risco absoluto de manifestar a doença, que é o que o artefato entrega.",
        ),
        relatorio.salvar_tabela(
            comp["riscos_proporcionais"],
            saida / "tabelas",
            "tabela_c2_riscos_proporcionais",
            "Tabela C2 — Teste de riscos proporcionais pelos resíduos de Schoenfeld escalonados",
            "Valor-p baixo indica que a razão de riscos muda ao longo do tempo, contrariando a hipótese central "
            "do modelo de Cox. Sob penetrância incompleta isso é esperado.",
        ),
        relatorio.salvar_tabela(
            comp["por_estrato"],
            saida / "tabelas",
            "tabela_c3_comparacao_por_estrato",
            "Tabela C3 — Comparação por estrato genotípico: S(∞) verdadeiro, estimado pelo modelo de cura mista e "
            "pelo Cox, e erro máximo de cada um em relação à curva teórica",
        ),
        relatorio.salvar_tabela(
            _cox.diferencas_entre_abordagens(comp),
            saida / "tabelas",
            "tabela_c4_diferencas_entre_abordagens",
            "Tabela C4 — Diferenças entre o modelo de cura mista do artefato e o modelo de Cox: o que cada um "
            "estima, o que pressupõe e o que isso significa para o aconselhamento",
        ),
    ]
    figs = [_cox.figura_comparacao(comp["curvas"], saida / "figuras" / "figura_c1_comparacao.png")] if figuras else []

    r = comp["resumo"].iloc[0]
    ph = comp["riscos_proporcionais"]
    coef = comp["coeficientes"]
    # Os três textos abaixo são montados a partir das tabelas desta execução: com um só lócus de risco a razão de
    # riscos não é estimável, e o que vale para dois lóci (riscos proporcionais rejeitados, Cox sem risco nulo no
    # estrato sem alelo) deixa de valer.
    estimaveis, nao_estimaveis = coef[coef.estimavel], coef[~coef.estimavel]
    txt_resultado = "; ".join(
        f"{c.covariavel}: HR = {c.razao_de_riscos_hr:.2f} [{c.hr_ic95_inf:.2f}–{c.hr_ic95_sup:.2f}]"
        for c in estimaveis.itertuples()
    )
    if len(nao_estimaveis):
        txt_resultado += ("; " if txt_resultado else "") + "; ".join(
            f"{c.covariavel}: razão de riscos não estimável" for c in nao_estimaveis.itertuples()
        )
        txt_resultado += (
            ". Na covariável não estimável todos os eventos ocorreram no maior valor da dosagem: sem nenhum evento "
            "nos demais genótipos, o coeficiente cresce sem limite (separação completa) e nenhum valor finito de "
            "razão de riscos descreve a passagem de risco nulo para risco positivo"
        )
    txt_resultado += f". Índice de concordância do Cox: {r.concordancia_cox:.4f}."

    ph_avaliadas = ph[ph.valor_p.notna()]
    if ph_avaliadas.empty:
        txt_ph = (
            "O teste de Schoenfeld não se aplica nesta coorte: sem razão de riscos estimável não há coeficiente "
            "cujos resíduos testar. A causa é a mesma que tornaria o pressuposto insustentável — fora do genótipo "
            "de risco o risco é nulo durante toda a vida, e não uma fração constante do risco dos demais. A "
            "comparação abaixo, portanto, **não autoriza** concluir que um modelo é melhor que o outro pelos "
            "números de ajuste."
        )
    elif bool(r.riscos_proporcionais_rejeitados):
        txt_ph = (
            "O teste de Schoenfeld **rejeita** a hipótese de riscos proporcionais ("
            + "; ".join(f"{p.covariavel}: p = {p.valor_p:.2e}" for p in ph_avaliadas.itertuples())
            + "). Era o esperado: sob penetrância incompleta a razão de riscos entre portadores e não "
            "portadores não é constante — ela sobe na faixa de início e cai depois, porque a fração que nunca "
            "manifesta esvazia o grupo em risco. A comparação abaixo, portanto, **não autoriza** concluir que "
            "um modelo é melhor que o outro pelos números de ajuste: o Cox está sendo aplicado fora do seu "
            "pressuposto."
        )
    else:
        txt_ph = (
            "O teste de Schoenfeld não rejeita a hipótese de riscos proporcionais nesta coorte ("
            + "; ".join(f"{p.covariavel}: p = {p.valor_p:.3f}" for p in ph_avaliadas.itertuples())
            + ")."
        )
    if len(ph_avaliadas) and len(ph_avaliadas) < len(ph):
        txt_ph += " A covariável sem razão de riscos estimável não entra no teste."

    por_estrato = comp["por_estrato"]
    if int(r.estratos_comparaveis):
        txt_comparacao = (
            f"Nos {int(r.estratos_comparaveis)} de {int(r.estratos)} estratos genotípicos em que os dois modelos "
            f"foram ajustados, o erro máximo médio em relação à curva teórica é {r.erro_max_medio_cura_mista:.4f} "
            f"para o modelo de cura mista e {r.erro_max_medio_cox_nos_comparaveis:.4f} para o Cox; o modelo de cura "
            f"mista fica mais próximo da verdade em {int(r.estratos_em_que_a_cura_mista_fica_mais_perto)} deles."
        )
    else:
        txt_comparacao = (
            "Nenhum estrato genotípico teve eventos suficientes para o ajuste do modelo de cura mista, de modo "
            "que não há erro a comparar entre os dois modelos."
        )
    sem_risco = por_estrato[por_estrato.S_inf_verdadeiro >= 1 - 1e-9]
    if len(sem_risco):
        txt_comparacao += (
            " Nos estratos sem o genótipo de risco a verdade é S(t) ≡ 1 (risco nulo). O modelo do artefato chega a "
            "esse resultado pela própria estrutura, F(t) = P(C)·π·G(t) com P(C) = 0; sem eventos, o ajustador de "
            "cura mista não é ajustado nesses estratos, e a Tabela C3 registra isso."
        )
        cox_desce = sem_risco[sem_risco.erro_max_cox > 0.005]
        if len(cox_desce):
            txt_comparacao += (
                " O Cox não reproduz o risco nulo ("
                + "; ".join(f"{e.estrato.replace('_', ' ')}: S = {e.S_inf_cox:.4f}" for e in cox_desce.itertuples())
                + " no horizonte): por construção ele aplica o risco de base a todos e só o escala por exp(βx), "
                "nunca o zera."
            )
        elif len(nao_estimaveis):
            txt_comparacao += (
                " O Cox também devolve S(t) ≡ 1 neles, mas só porque o coeficiente divergiu: sem razão de riscos "
                "estimável ele se reduz, na prática, à curva de Kaplan-Meier do genótipo de risco, e deixa de "
                "oferecer uma razão de riscos interpretável."
            )
    txt_comparacao += " Ver a Tabela C4 para o quadro completo das diferenças."
    secoes = [
        (
            "Configuração",
            f"Coorte sintética de {_n(n)} fecundações do mesmo casal (seed {seed}, sexo do descendente "
            f"{sexo or 'não informado'}, horizonte {horizonte:.0f} anos), gerada pelo mesmo Monte Carlo que alimenta "
            f"o restante do artefato. Lóci: {', '.join(l.rotulo for l in loci)}. Covariáveis do Cox: dosagem "
            f"alélica 0/1/2 do descendente em cada lócus. Eventos observados: {_n(r.eventos)} de {_n(r.n)}.",
        ),
        ("Resultado do modelo de Cox", txt_resultado),
        ("Pressuposto de riscos proporcionais", txt_ph),
        ("Comparação com o modelo de cura mista", txt_comparacao),
        (
            "Limitações desta comparação",
            "A coorte é sintética e gerada pelo próprio modelo de cura mista, o que favorece esse modelo por "
            "construção; o resultado mostra coerência interna da implementação, não superioridade empírica em "
            "dados reais. O Cox foi ajustado sem estratificação e sem termos dependentes do tempo, que poderiam "
            "acomodar parte da não proporcionalidade. O modelo de cura mista do artefato permanece inalterado: o "
            "Cox é acréscimo comparativo.",
        ),
    ]
    rel = relatorio.escrever_relatorio(
        saida, "Modelo de Cox como comparação ao modelo de cura mista", secoes, tabelas, figs
    )
    relatorio.escrever_metadados(
        saida,
        data=_dt.datetime.now().isoformat(timespec="seconds"),
        n=n,
        seed=seed,
        sexo=sexo,
        horizonte=horizonte,
        vcf_mae=str(vcf_mae),
        vcf_pai=str(vcf_pai),
        laudo_c9orf72=laudo or None,
        loci=[l.rotulo for l in loci],
        covariaveis=comp["cox"].covariaveis_,
        covariaveis_nao_estimaveis=list(comp["cox"].nao_estimaveis_),
        riscos_proporcionais_rejeitados=bool(r.riscos_proporcionais_rejeitados),
        tempo_total_s=round(time.perf_counter() - t_ini, 2),
        saida_limpa=removidos,
    )
    return {"saida": saida, "relatorio": rel, "tabelas": tabelas, "figuras": figs, "res": res, **comp}
