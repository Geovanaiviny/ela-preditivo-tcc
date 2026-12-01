"""Testes do CSV cadastral do paciente e da interface web de tela única.

A interface é uma camada de interação: estes testes verificam que ela valida a entrada, bloqueia a execução
quando falta arquivo obrigatório e, no caminho feliz, devolve exatamente os números que o pipeline calculou —
nunca valores próprios.
"""

from __future__ import annotations

import io

import pytest

from ela_preditivo import paciente, pipeline
from ela_preditivo.paciente import ErroCSVPaciente, ler_csv_paciente

flask = pytest.importorskip("flask", reason="interface opcional: instale com o extra [interface]")

CSV_OK = b"nome,descricao,sexo,idade_atual,c9orf72_mae,c9orf72_pai\ncaso,teste,F,30,45,\n"


# ---------------------------------------------------------------------------
# CSV do paciente
# ---------------------------------------------------------------------------
def test_csv_minimo_so_com_as_colunas_obrigatorias():
    d = ler_csv_paciente(b"sexo,idade_atual\nM,42\n")
    assert (d.sexo, d.idade_atual) == ("M", 42.0)
    assert d.laudo_c9orf72 is None
    assert d.kwargs_pipeline()["sexo"] == "M"


def test_csv_completo_vira_argumentos_do_pipeline():
    d = ler_csv_paciente(CSV_OK)
    assert d.laudo_c9orf72 == {"mae": 45}
    kw = d.kwargs_pipeline()
    assert kw["idade_atual"] == 30.0 and kw["rotulo"] == "teste"
    # as chaves precisam casar com a assinatura de pipeline.executar
    import inspect

    assert set(kw) <= set(inspect.signature(pipeline.executar).parameters)


def test_csv_aceita_bom_ponto_e_virgula_e_virgula_decimal():
    d = ler_csv_paciente("﻿sexo;idade_atual;c9orf72_mae\nF;30,5;45 2\n".encode("utf-8"))
    assert d.idade_atual == 30.5 and d.c9orf72_mae == (45, 2)


def test_csv_aceita_latin1():
    d = ler_csv_paciente("nome,sexo,idade_atual\nmãe,F,30\n".encode("latin-1"))
    assert d.sexo == "F"


def test_valores_em_branco_viram_nao_informado_com_aviso():
    d = ler_csv_paciente(b"sexo,idade_atual\n,\n")
    assert d.sexo is None and d.idade_atual is None
    assert len(d.avisos) == 2


@pytest.mark.parametrize(
    "conteudo,trecho",
    [
        (b"", "vazio"),
        (b"sexo,idade_atual\n", "nenhuma linha"),
        (b"nome\nx\n", "colunas obrigatórias ausentes"),
        (b"sexo,idade_atual\nX,30\n", "'sexo'"),
        (b"sexo,idade_atual\nF,-1\n", "'idade_atual'"),
        (b"sexo,idade_atual\nF,999\n", "horizonte"),
        (b"sexo,idade_atual\nF,trinta\n", "'idade_atual'"),
        (b"sexo,idade_atual,c9orf72_mae\nF,30,quarenta\n", "'c9orf72_mae'"),
        (b"sexo,idade_atual,c9orf72_mae\nF,30,1 2 3\n", "no máximo 2 alelos"),
        (b"sexo,idade_atual\nF,30\nM,40\n", "uma única linha"),
    ],
)
def test_csv_invalido_e_recusado_com_motivo(conteudo, trecho):
    with pytest.raises(ErroCSVPaciente) as exc:
        ler_csv_paciente(conteudo)
    assert any(trecho in p for p in exc.value.problemas)


def test_varias_linhas_com_selecao_pelo_nome():
    d = ler_csv_paciente(b"nome,sexo,idade_atual\na,F,30\nb,M,40\n", nome_registro="b")
    assert (d.sexo, d.idade_atual) == ("M", 40.0)


def test_coluna_desconhecida_e_ignorada_com_aviso():
    d = ler_csv_paciente(b"sexo,idade_atual,inventada\nF,30,x\n")
    assert d.colunas_ignoradas == ["inventada"]
    assert any("não reconhecidas" in a for a in d.avisos)


def test_modelo_csv_do_download_e_valido():
    d = ler_csv_paciente(paciente.MODELO_CSV.encode("utf-8"))
    assert d.sexo == "F"


def test_exemplo_do_repositorio_e_valido():
    from ela_preditivo import DIR_DADOS

    d = ler_csv_paciente(DIR_DADOS / "paciente_exemplo.csv")
    assert d.sexo == "F" and d.idade_atual == 30.0 and d.laudo_c9orf72 == {"mae": 45}


# ---------------------------------------------------------------------------
# Interface
# ---------------------------------------------------------------------------
@pytest.fixture(scope="module")
def cliente(tmp_path_factory):
    from ela_preditivo.interface.app import criar_app

    app = criar_app(
        raiz_execucoes=tmp_path_factory.mktemp("execucoes"),
        base_clinvar=False,  # só a tabela curada: não depende de dados_reais/ nesta máquina
        n=2_000,
        motor="numpy",  # mais rápido que o PyMC e com a mesma semântica (verificado em test_nucleo_estocastico)
    )
    app.config["TESTING"] = True
    return app.test_client()


def _vcfs(dir_cenarios, numero=3):
    return (
        (dir_cenarios / f"cenario_{numero}_mae.vcf").read_bytes(),
        (dir_cenarios / f"cenario_{numero}_pai.vcf").read_bytes(),
    )


def _envio(csv_bytes, mae, pai, nomes=("p.csv", "mae.vcf", "pai.vcf")):
    return {
        "csv_paciente": (io.BytesIO(csv_bytes), nomes[0]),
        "vcf_mae": (io.BytesIO(mae), nomes[1]),
        "vcf_pai": (io.BytesIO(pai), nomes[2]),
    }


def test_pagina_abre_com_os_campos_de_envio_e_o_aviso_legal(cliente):
    html = cliente.get("/").get_data(as_text=True)
    assert cliente.get("/").status_code == 200
    assert 'id="csv_paciente"' in html  # CSV do paciente, campo próprio
    assert 'id="vcfs"' in html and "multiple" in html  # um campo só, aceitando vários VCFs
    assert 'id="lista-vcfs"' in html  # a lista onde cada arquivo ganha o seletor de parentesco
    assert "Não constitui diagnóstico" in html
    assert 'id="aba-resultado"' in html and "disabled" in html


def test_modelo_csv_e_servido_para_download(cliente):
    r = cliente.get("/api/modelo-csv")
    assert r.status_code == 200
    assert "attachment" in r.headers["Content-Disposition"]
    ler_csv_paciente(r.get_data())  # o modelo baixado precisa passar na própria validação


def test_execucao_bloqueada_sem_nenhum_vcf(cliente):
    r = cliente.post(
        "/api/analisar", data={"csv_paciente": (io.BytesIO(CSV_OK), "p.csv")}, content_type="multipart/form-data"
    )
    assert r.status_code == 400
    corpo = r.get_json()
    assert corpo["ok"] is False and corpo["etapa"] == "arquivos"
    assert any("pelo menos um arquivo VCF" in p for p in corpo["problemas"])


def test_execucao_bloqueada_sem_o_csv(cliente, dir_cenarios):
    mae, _ = _vcfs(dir_cenarios)
    r = cliente.post(
        "/api/analisar",
        data={"vcf_0": (io.BytesIO(mae), "mae.vcf"), "parentesco_0": "mae"},
        content_type="multipart/form-data",
    )
    assert r.status_code == 400
    assert any("CSV" in p for p in r.get_json()["problemas"])


def test_extensao_errada_e_recusada_antes_de_processar(cliente, dir_cenarios):
    mae, pai = _vcfs(dir_cenarios)
    r = cliente.post(
        "/api/analisar",
        data=_envio(CSV_OK, mae, pai, nomes=("p.txt", "mae.vcf", "pai.vcf")),
        content_type="multipart/form-data",
    )
    assert r.status_code == 400 and r.get_json()["etapa"] == "arquivos"


def test_csv_invalido_e_recusado_com_a_mensagem_do_validador(cliente, dir_cenarios):
    mae, pai = _vcfs(dir_cenarios)
    r = cliente.post(
        "/api/analisar", data=_envio(b"sexo,idade_atual\nZ,30\n", mae, pai), content_type="multipart/form-data"
    )
    assert r.status_code == 400
    corpo = r.get_json()
    assert corpo["etapa"] == "csv" and any("sexo" in p for p in corpo["problemas"])


def test_vcf_invalido_e_recusado_sem_derrubar_o_servidor(cliente, dir_cenarios):
    _, pai = _vcfs(dir_cenarios)
    r = cliente.post(
        "/api/analisar", data=_envio(CSV_OK, b"isto nao e um VCF\n", pai), content_type="multipart/form-data"
    )
    assert r.status_code == 400 and r.get_json()["etapa"] == "vcf"


def test_analise_completa_devolve_os_numeros_do_pipeline(cliente, dir_cenarios):
    """Caminho feliz (cenário 3 do TCC): a resposta precisa trazer os mesmos valores que o pipeline calcula."""
    mae, pai = _vcfs(dir_cenarios, 3)
    r = cliente.post("/api/analisar", data=_envio(CSV_OK, mae, pai), content_type="multipart/form-data")
    assert r.status_code == 200
    d = r.get_json()
    assert d["ok"] and d["tem_locus"]

    genes = {l["gene"] for l in d["loci"]}
    assert genes == {"SOD1", "C9orf72"}  # o laudo de 45 repetições do CSV virou lócus do C9orf72

    # P(portador) de dois lóci dominantes independentes com um genitor heterozigoto cada: 1 − 0,5 × 0,5
    assert d["combinado"]["p_portador_qualquer_exato"] == pytest.approx(0.75, abs=1e-9)
    # risco combinado = 1 − ∏(1 − P(C)·π); com a calibração da literatura, ≈ 39%
    assert 0.30 < d["combinado"]["p_manifesta_qualquer_exato"] < 0.45

    # curvas: uma série por lócus mais a combinada, monótonas e dentro da banda de 95%
    unidades = {s["unidade"] for s in d["curvas"]}
    assert "qualquer lócus" in unidades and len(unidades) == 3
    for s in d["curvas"]:
        assert s["F"] == sorted(s["F"])
        assert all(lo <= f <= hi for lo, f, hi in zip(s["F_q025"], s["F"], s["F_q975"]))
        assert s["F"][0] == pytest.approx(0.0, abs=1e-9)

    # o CSV trouxe idade atual: a tela recebe o risco condicional nessa idade
    assert d["condicional"] and all(0 <= x["risco_10_anos"] <= x["risco_20_anos"] <= 1 for x in d["condicional"])

    assert {f["nome"] for f in d["figuras"]} >= {"figura_04_risco_temporal.png"}
    assert "Não constitui diagnóstico" in d["aviso_legal"]


def test_resultado_declara_as_limitacoes_de_personalizacao(cliente, dir_cenarios):
    mae, pai = _vcfs(dir_cenarios, 3)
    d = cliente.post("/api/analisar", data=_envio(CSV_OK, mae, pai), content_type="multipart/form-data").get_json()
    texto = " ".join(d["limitacoes"]).lower()
    assert "ancestralidade" in texto and "histórico familiar" in texto and "independência" in texto


def test_figura_so_e_servida_para_nome_conhecido(cliente, dir_cenarios):
    mae, pai = _vcfs(dir_cenarios, 3)
    d = cliente.post("/api/analisar", data=_envio(CSV_OK, mae, pai), content_type="multipart/form-data").get_json()
    assert cliente.get(d["figuras"][0]["url"]).status_code == 200
    assert cliente.get(f"/api/figura/{d['execucao']}/relatorio.md").status_code == 404
    assert cliente.get(f"/api/figura/{d['execucao']}/../../etc/passwd").status_code in (308, 404)


def test_cenario_sem_locus_de_risco_explica_em_vez_de_mostrar_resultado_vazio(cliente, dir_cenarios):
    """Cenário 1 sem laudo do C9orf72 tem lócus; o cenário 2 sem laudo não tem — a tela precisa dizer isso."""
    mae, pai = _vcfs(dir_cenarios, 2)
    csv_sem_laudo = b"sexo,idade_atual\nF,30\n"
    d = cliente.post(
        "/api/analisar", data=_envio(csv_sem_laudo, mae, pai), content_type="multipart/form-data"
    ).get_json()
    assert d["ok"] and d["tem_locus"] is False
    assert "Nenhum lócus de risco" in d["mensagem"]
    assert d["relatorio_md"]


# ---------------------------------------------------------------------------
# Delimitação da personalização (relatório e tela dizem a mesma coisa)
# ---------------------------------------------------------------------------
def test_tela_usa_o_texto_unico_do_pacote():
    from ela_preditivo import DELIMITACAO_PERSONALIZACAO
    from ela_preditivo.interface.app import LIMITACOES

    assert LIMITACOES == list(DELIMITACAO_PERSONALIZACAO)


def test_relatorio_de_cada_execucao_declara_a_delimitacao(tmp_path, dir_cenarios):
    from ela_preditivo import pipeline

    pipeline.executar(
        dir_cenarios / "cenario_3_mae.vcf",
        dir_cenarios / "cenario_3_pai.vcf",
        tmp_path / "d",
        sexo="F",
        n=1_000,
        motor="numpy",
        laudo_c9orf72={"mae": 45},
        base_clinvar=False,
        figuras=False,
    )
    texto = (tmp_path / "d" / "relatorio.md").read_text(encoding="utf-8")
    assert "## Delimitação da personalização" in texto
    assert "Ancestralidade NÃO é avaliada" in texto
    assert "não é histórico familiar" in texto
    assert "independência entre genes" in texto


def test_a_delimitacao_nao_promete_o_que_nao_existe():
    """Nenhuma frase pode afirmar que o artefato usa ancestralidade ou histórico familiar."""
    from ela_preditivo import DELIMITACAO_PERSONALIZACAO

    texto = " ".join(DELIMITACAO_PERSONALIZACAO).lower()
    assert "ancestralidade não é avaliada" in texto
    assert "não usa histórico familiar" in texto
    for promessa in ("avalia a ancestralidade", "utiliza histórico familiar", "considera o histórico familiar"):
        assert promessa not in texto


# ---------------------------------------------------------------------------
# Envio por parentesco: avós e tios no lugar de um genitor sem VCF
# ---------------------------------------------------------------------------
def _por_parentesco(csv_bytes, pares):
    """pares: [(parentesco, bytes do VCF, nome do arquivo)]."""
    dados = {"csv_paciente": (io.BytesIO(csv_bytes), "p.csv")}
    for i, (parentesco, conteudo, nome) in enumerate(pares):
        dados[f"vcf_{i}"] = (io.BytesIO(conteudo), nome)
        dados[f"parentesco_{i}"] = parentesco
    return dados


def test_parentescos_oferecidos_pela_tela(cliente):
    opcoes = cliente.get("/api/parentescos").get_json()["opcoes"]
    assert {o["valor"] for o in opcoes} == {
        "mae",
        "pai",
        "avo_materna",
        "avo_materno",
        "avo_paterna",
        "avo_paterno",
        "tio_materno",
        "tio_paterno",
    }
    assert {o["linhagem"] for o in opcoes} == {"materna", "paterna"}


def test_parentesco_nao_declarado_bloqueia_a_execucao(cliente, dir_cenarios):
    mae, _ = _vcfs(dir_cenarios)
    r = cliente.post(
        "/api/analisar",
        data={"csv_paciente": (io.BytesIO(CSV_OK), "p.csv"), "vcf_0": (io.BytesIO(mae), "x.vcf")},
        content_type="multipart/form-data",
    )
    assert r.status_code == 400
    assert any("de quem é o arquivo" in p for p in r.get_json()["problemas"])


def test_dois_arquivos_com_o_mesmo_parentesco_sao_recusados(cliente, dir_cenarios):
    mae, pai = _vcfs(dir_cenarios)
    r = cliente.post(
        "/api/analisar",
        data=_por_parentesco(CSV_OK, [("mae", mae, "a.vcf"), ("mae", pai, "b.vcf")]),
        content_type="multipart/form-data",
    )
    assert r.status_code == 400
    assert any("mesmo parentesco" in p for p in r.get_json()["problemas"])


def test_avo_paterno_no_lugar_do_pai_reduz_a_transmissao_a_metade(cliente, dir_cenarios):
    """Cenário 1: com o VCF do pai, P(herdar) = 0,50; com o mesmo arquivo como avô paterno, 0,25."""
    mae = (dir_cenarios / "cenario_1_mae.vcf").read_bytes()
    pai = (dir_cenarios / "cenario_1_pai.vcf").read_bytes()
    csv = b"sexo,idade_atual\nF,30\n"

    com_pai = cliente.post(
        "/api/analisar",
        data=_por_parentesco(csv, [("mae", mae, "mae.vcf"), ("pai", pai, "pai.vcf")]),
        content_type="multipart/form-data",
    ).get_json()
    com_avo = cliente.post(
        "/api/analisar",
        data=_por_parentesco(csv, [("mae", mae, "mae.vcf"), ("avo_paterno", pai, "avo.vcf")]),
        content_type="multipart/form-data",
    ).get_json()

    assert com_pai["ok"] and com_avo["ok"]
    assert com_pai["loci"][0]["p_portador_exato"] == pytest.approx(0.50)
    assert com_avo["loci"][0]["p_portador_exato"] == pytest.approx(0.25)
    # o risco de manifestar cai na mesma proporção (a penetrância não muda)
    assert com_avo["loci"][0]["p_manifesta_exato"] == pytest.approx(
        com_pai["loci"][0]["p_manifesta_exato"] / 2, rel=1e-9
    )


def test_tio_portador_equivale_a_um_avo_heterozigoto(cliente, dir_cenarios):
    mae = (dir_cenarios / "cenario_1_mae.vcf").read_bytes()
    pai = (dir_cenarios / "cenario_1_pai.vcf").read_bytes()
    csv = b"sexo,idade_atual\nF,30\n"
    por_tio = cliente.post(
        "/api/analisar",
        data=_por_parentesco(csv, [("mae", mae, "m.vcf"), ("tio_paterno", pai, "tio.vcf")]),
        content_type="multipart/form-data",
    ).get_json()
    por_avo = cliente.post(
        "/api/analisar",
        data=_por_parentesco(csv, [("mae", mae, "m.vcf"), ("avo_paterno", pai, "avo.vcf")]),
        content_type="multipart/form-data",
    ).get_json()
    assert por_tio["loci"][0]["p_portador_exato"] == pytest.approx(por_avo["loci"][0]["p_portador_exato"])


def test_tela_mostra_a_origem_de_cada_linhagem(cliente, dir_cenarios):
    mae = (dir_cenarios / "cenario_1_mae.vcf").read_bytes()
    pai = (dir_cenarios / "cenario_1_pai.vcf").read_bytes()
    d = cliente.post(
        "/api/analisar",
        data=_por_parentesco(b"sexo,idade_atual\nF,30\n", [("mae", mae, "m.vcf"), ("avo_paterno", pai, "a.vcf")]),
        content_type="multipart/form-data",
    ).get_json()
    por_linhagem = {l["linhagem"]: l for l in d["linhagens"]}
    assert por_linhagem["materna"]["origem"] == "mãe" and not por_linhagem["materna"]["reconstruida"]
    assert por_linhagem["paterna"]["origem"] == "avô paterno" and por_linhagem["paterna"]["reconstruida"]
    assert {p["parentesco"] for p in d["parentes"]} == {"mae", "avo_paterno"}
    assert any("não tem VCF" in a for a in d["avisos"])


def test_uma_linhagem_sem_arquivo_avisa_e_nao_quebra(cliente, dir_cenarios):
    """Só a linhagem materna tem dados: o cenário 3 mantém o C9orf72 e perde o SOD1 do pai."""
    mae = (dir_cenarios / "cenario_3_mae.vcf").read_bytes()
    d = cliente.post(
        "/api/analisar",
        data=_por_parentesco(b"sexo,idade_atual,c9orf72_mae\nF,30,45\n", [("mae", mae, "m.vcf")]),
        content_type="multipart/form-data",
    ).get_json()
    assert d["ok"] and d["tem_locus"]
    assert {l["gene"] for l in d["loci"]} == {"C9orf72"}
    assert any("nenhum arquivo enviado" in a for a in d["avisos"])


def test_laudo_do_c9orf72_pode_vir_de_uma_avo(cliente, dir_cenarios):
    """A expansão entra pelo laudo (TCC 4.2.1); vindo da avó materna, τ cai de 1/2 para 1/4."""
    mae = (dir_cenarios / "cenario_3_mae.vcf").read_bytes()
    pai = (dir_cenarios / "cenario_3_pai.vcf").read_bytes()
    d = cliente.post(
        "/api/analisar",
        data=_por_parentesco(
            b"sexo,idade_atual,c9orf72_avo_materna\nF,30,45\n",
            [("avo_materna", mae, "avo.vcf"), ("pai", pai, "pai.vcf")],
        ),
        content_type="multipart/form-data",
    ).get_json()
    assert d["ok"]
    por_gene = {l["gene"]: l for l in d["loci"]}
    assert por_gene["C9orf72"]["p_portador_exato"] == pytest.approx(0.25)
    assert por_gene["SOD1"]["p_portador_exato"] == pytest.approx(0.50)


def test_caminho_classico_mae_e_pai_continua_identico(cliente, dir_cenarios):
    """Enviar mãe e pai pelo novo formato dá exatamente o mesmo que pelos campos antigos."""
    mae, pai = _vcfs(dir_cenarios, 3)
    antigo = cliente.post("/api/analisar", data=_envio(CSV_OK, mae, pai), content_type="multipart/form-data").get_json()
    novo = cliente.post(
        "/api/analisar",
        data=_por_parentesco(CSV_OK, [("mae", mae, "mae.vcf"), ("pai", pai, "pai.vcf")]),
        content_type="multipart/form-data",
    ).get_json()
    assert [l["p_portador_exato"] for l in antigo["loci"]] == [l["p_portador_exato"] for l in novo["loci"]]
    assert antigo["combinado"]["p_manifesta_qualquer_exato"] == pytest.approx(
        novo["combinado"]["p_manifesta_qualquer_exato"]
    )


# ---------------------------------------------------------------------------
# Laudo de repetições do C9orf72: campo na tela, coluna do CSV, ou os dois
# ---------------------------------------------------------------------------
def _com_laudo(csv_bytes, pares, laudos=None):
    """pares: [(parentesco, bytes, nome)]; laudos: {indice: texto digitado na tela}."""
    dados = {"csv_paciente": (io.BytesIO(csv_bytes), "p.csv")}
    for i, (parentesco, conteudo, nome) in enumerate(pares):
        dados[f"vcf_{i}"] = (io.BytesIO(conteudo), nome)
        dados[f"parentesco_{i}"] = parentesco
        if laudos and laudos.get(i) is not None:
            dados[f"c9orf72_{i}"] = laudos[i]
    return dados


def test_laudo_digitado_na_tela_faz_o_c9orf72_entrar(cliente, dir_cenarios):
    """A expansão não é lida do VCF: sem laudo o gene some, com laudo ele entra."""
    mae, pai = _vcfs(dir_cenarios, 2)
    csv = b"sexo,idade_atual\nF,30\n"
    sem = cliente.post(
        "/api/analisar",
        data=_com_laudo(csv, [("mae", mae, "m.vcf"), ("pai", pai, "p.vcf")]),
        content_type="multipart/form-data",
    ).get_json()
    com = cliente.post(
        "/api/analisar",
        data=_com_laudo(csv, [("mae", mae, "m.vcf"), ("pai", pai, "p.vcf")], {0: "45"}),
        content_type="multipart/form-data",
    ).get_json()
    assert sem["tem_locus"] is False
    assert com["tem_locus"] and {l["gene"] for l in com["loci"]} == {"C9orf72"}
    assert com["loci"][0]["p_portador_exato"] == pytest.approx(0.5)
    assert "mãe: 45 repetições" in com["paciente"]["laudo_c9orf72"]


def test_sem_nenhum_laudo_a_tela_explica_que_o_vcf_nao_detecta_a_expansao(cliente, dir_cenarios):
    mae, pai = _vcfs(dir_cenarios, 2)
    d = cliente.post(
        "/api/analisar",
        data=_com_laudo(b"sexo,idade_atual\nF,30\n", [("mae", mae, "m.vcf"), ("pai", pai, "p.vcf")]),
        content_type="multipart/form-data",
    ).get_json()
    aviso = " ".join(d["avisos"])
    assert "Nenhum laudo de repetições do C9orf72" in aviso
    assert "não é detectada por VCF" in aviso


def test_laudo_da_tela_e_do_csv_divergentes_sao_recusados(cliente, dir_cenarios):
    """O orientador pediu para não permitir divergência entre o CSV e o que é informado manualmente."""
    mae, pai = _vcfs(dir_cenarios, 2)
    r = cliente.post(
        "/api/analisar",
        data=_com_laudo(
            b"sexo,idade_atual,c9orf72_mae\nF,30,45\n", [("mae", mae, "m.vcf"), ("pai", pai, "p.vcf")], {0: "60"}
        ),
        content_type="multipart/form-data",
    )
    assert r.status_code == 400
    assert any("não bate com a coluna c9orf72_mae" in p for p in r.get_json()["problemas"])


def test_laudo_igual_nos_dois_lugares_e_aceito(cliente, dir_cenarios):
    mae, pai = _vcfs(dir_cenarios, 2)
    d = cliente.post(
        "/api/analisar",
        data=_com_laudo(
            b"sexo,idade_atual,c9orf72_mae\nF,30,45\n", [("mae", mae, "m.vcf"), ("pai", pai, "p.vcf")], {0: "45"}
        ),
        content_type="multipart/form-data",
    ).get_json()
    assert d["ok"] and d["tem_locus"]


def test_laudo_invalido_na_tela_usa_a_mesma_validacao_do_csv(cliente, dir_cenarios):
    mae, pai = _vcfs(dir_cenarios, 2)
    r = cliente.post(
        "/api/analisar",
        data=_com_laudo(b"sexo,idade_atual\nF,30\n", [("mae", mae, "m.vcf"), ("pai", pai, "p.vcf")], {0: "quarenta"}),
        content_type="multipart/form-data",
    )
    assert r.status_code == 400
    problema = r.get_json()["problemas"][0]
    assert "repetições do C9orf72" in problema and "CSV" not in problema


def test_laudo_de_uma_avo_entra_pela_tela_com_tau_reduzido(cliente, dir_cenarios):
    """Avó com a expansão e sem VCF do genitor: τ = 1/4 em vez de 1/2."""
    mae, pai = _vcfs(dir_cenarios, 2)
    d = cliente.post(
        "/api/analisar",
        data=_com_laudo(
            b"sexo,idade_atual\nF,30\n", [("avo_materna", mae, "avo.vcf"), ("pai", pai, "p.vcf")], {0: "45"}
        ),
        content_type="multipart/form-data",
    ).get_json()
    assert d["loci"][0]["p_portador_exato"] == pytest.approx(0.25)
    assert "avó materna: 45 repetições" in d["paciente"]["laudo_c9orf72"]


def test_dois_alelos_no_campo_da_tela(cliente, dir_cenarios):
    mae, pai = _vcfs(dir_cenarios, 2)
    d = cliente.post(
        "/api/analisar",
        data=_com_laudo(b"sexo,idade_atual\nF,30\n", [("mae", mae, "m.vcf"), ("pai", pai, "p.vcf")], {0: "45 2"}),
        content_type="multipart/form-data",
    ).get_json()
    assert d["ok"] and d["tem_locus"]
    assert "45 / 2" in d["paciente"]["laudo_c9orf72"]


def test_laudo_de_parente_sem_arquivo_e_descartado_e_informado(cliente, dir_cenarios):
    """Coluna c9orf72_mae no CSV sem VCF da mãe: o laudo não tem linhagem a que se prender."""
    mae, pai = _vcfs(dir_cenarios, 2)
    d = cliente.post(
        "/api/analisar",
        data=_com_laudo(
            b"sexo,idade_atual,c9orf72_mae\nF,30,45\n",
            [("avo_materna", mae, "avo.vcf"), ("pai", pai, "p.vcf")],
            {0: "45"},
        ),
        content_type="multipart/form-data",
    ).get_json()
    assert d["paciente"]["laudo_c9orf72"] == "avó materna: 45 repetições"  # a mãe não aparece
    assert any("nenhum arquivo VCF de mãe foi enviado" in a for a in d["avisos"])
    assert d["loci"][0]["p_portador_exato"] == pytest.approx(0.25)  # só a avó entrou


# ---------------------------------------------------------------------------
# Download do resultado: tabela de estimativas em CSV e relatório em PDF
# ---------------------------------------------------------------------------
CSV_COM_NOME = b"nome,descricao,sexo,idade_atual,c9orf72_mae,c9orf72_pai\nPACIENTEXYZ,caso de teste,F,30,45,\n"


@pytest.fixture(scope="module")
def analise_c3(cliente, dir_cenarios):
    mae, pai = _vcfs(dir_cenarios, 3)
    resposta = cliente.post("/api/analisar", data=_envio(CSV_COM_NOME, mae, pai), content_type="multipart/form-data")
    return resposta.get_json()


def _paginas(pdf: bytes) -> int:
    import re

    return len(re.findall(rb"/Type\s*/Page\b", pdf))


def test_resposta_traz_os_enderecos_de_download(analise_c3):
    d = analise_c3
    assert d["downloads"]["pdf"] == f"/api/relatorio/{d['execucao']}/relatorio.pdf"
    assert d["downloads"]["csv"] == f"/api/relatorio/{d['execucao']}/estimativas.csv"
    assert d["figuras"]  # a lista de figuras continua na resposta


def test_csv_das_estimativas_e_a_tabela_3_pronta_para_planilha(cliente, analise_c3):
    import pandas as pd

    r = cliente.get(analise_c3["downloads"]["csv"])
    assert r.status_code == 200 and r.mimetype == "text/csv"
    assert "attachment" in r.headers["Content-Disposition"] and ".csv" in r.headers["Content-Disposition"]
    bruto = r.get_data()
    assert bruto.startswith(b"\xef\xbb\xbf")  # marca de UTF-8, para a planilha acertar os acentos
    texto = bruto.decode("utf-8-sig")
    assert ";dominante;0;1;0,5;" in texto  # dosagens inteiras e vírgula decimal, sem ponto nos números
    assert texto.splitlines()[-1].startswith("—;qualquer lócus;independência;;;0,75;")  # células vazias preservadas
    baixado = pd.read_csv(io.BytesIO(bruto), sep=";", decimal=",", encoding="utf-8-sig")
    assert len(baixado) == len(analise_c3["loci"]) + 1 and baixado.variante.iloc[-1] == "qualquer lócus"
    # mesmas colunas e mesmos valores da Tabela 3 gravada pelo pipeline na pasta da execução
    raiz = cliente.application.config["RAIZ_EXECUCOES"]
    tabela = pd.read_csv(raiz / analise_c3["execucao"] / "tabelas" / "tabela_03_risco_vitalicio.csv")
    pd.testing.assert_frame_equal(baixado, tabela)
    # e os mesmos números que a tela mostrou
    assert baixado.p_manifesta_exato.iloc[-1] == pytest.approx(analise_c3["combinado"]["p_manifesta_qualquer_exato"])


def test_pdf_do_relatorio_e_gerado_uma_vez_e_reaproveitado(cliente, analise_c3):
    r = cliente.get(analise_c3["downloads"]["pdf"])
    assert r.status_code == 200 and r.mimetype == "application/pdf"
    assert "attachment" in r.headers["Content-Disposition"] and ".pdf" in r.headers["Content-Disposition"]
    pdf = r.get_data()
    assert pdf.startswith(b"%PDF-") and _paginas(pdf) >= 3
    assert cliente.get(analise_c3["downloads"]["pdf"]).get_data() == pdf  # segunda vez: o mesmo arquivo
    pasta = cliente.application.config["RAIZ_EXECUCOES"] / analise_c3["execucao"]
    assert (pasta / "relatorio.pdf").is_file() and not list(pasta.glob(".*.tmp"))


def test_metadados_do_pdf_nao_levam_o_paciente_nem_a_pasta(cliente, analise_c3):
    pdf = cliente.get(analise_c3["downloads"]["pdf"]).get_data()
    raiz = str(cliente.application.config["RAIZ_EXECUCOES"])
    for proibido in ("PACIENTEXYZ", raiz):
        assert proibido.encode("latin-1") not in pdf
        assert proibido.encode("utf-16-be") not in pdf


def test_sem_locus_de_risco_ha_pdf_e_nao_ha_csv(cliente, dir_cenarios):
    mae, pai = _vcfs(dir_cenarios, 2)
    d = cliente.post(
        "/api/analisar", data=_envio(b"sexo,idade_atual\nF,30\n", mae, pai), content_type="multipart/form-data"
    ).get_json()
    assert d["tem_locus"] is False and d["downloads"]["csv"] is None
    assert cliente.get(f"/api/relatorio/{d['execucao']}/estimativas.csv").status_code == 404
    r = cliente.get(d["downloads"]["pdf"])
    assert r.status_code == 200 and r.get_data().startswith(b"%PDF-")


def test_download_recusa_execucao_e_arquivo_fora_do_previsto(cliente, analise_c3):
    execucao = analise_c3["execucao"]
    assert cliente.get("/api/relatorio/0123456789abcdef/relatorio.pdf").status_code == 404  # execução que não existe
    assert cliente.get(f"/api/relatorio/{execucao.upper()}/relatorio.pdf").status_code == 404
    assert cliente.get(f"/api/relatorio/{execucao}x/relatorio.pdf").status_code == 404
    for nome in ("relatorio.md", "metadados.json", "resposta.json", "entrada/mae.vcf"):
        assert cliente.get(f"/api/relatorio/{execucao}/{nome}").status_code == 404
    assert cliente.get(f"/api/relatorio/{execucao}/../../etc/passwd").status_code in (308, 404)


def test_pedidos_simultaneos_geram_o_pdf_uma_unica_vez(cliente, dir_cenarios, monkeypatch):
    import threading
    import time

    from ela_preditivo.interface import relatorio_pdf

    mae, pai = _vcfs(dir_cenarios, 1)
    d = cliente.post(
        "/api/analisar", data=_envio(b"sexo,idade_atual\nF,30\n", mae, pai), content_type="multipart/form-data"
    ).get_json()
    original, chamadas = relatorio_pdf.gerar_pdf, []

    def lento(*args, **kwargs):
        chamadas.append(1)
        time.sleep(0.3)
        return original(*args, **kwargs)

    monkeypatch.setattr(relatorio_pdf, "gerar_pdf", lento)
    respostas = []

    def pedir():
        respostas.append(cliente.application.test_client().get(d["downloads"]["pdf"]).status_code)

    pedidos = [threading.Thread(target=pedir) for _ in range(4)]
    for t in pedidos:
        t.start()
    for t in pedidos:
        t.join()
    assert respostas == [200] * 4 and len(chamadas) == 1


def test_numeros_do_pdf_seguem_o_arredondamento_da_tela():
    from ela_preditivo.interface.relatorio_pdf import _num, _pct

    assert _pct(0.0625) == "6,3%"  # 6,25 arredonda para cima, como no navegador
    assert _pct(0.391) == "39,1%" and _pct(0.5, 0) == "50%"
    assert _num(52.84) == "52,8" and _num(0.25, 3) == "0,250"
    assert _pct(None) == "—" and _num(float("nan")) == "—" and _pct("texto") == "—"


def test_quebra_de_linha_do_pdf_respeita_a_largura_e_nao_perde_texto():
    from ela_preditivo.interface.relatorio_pdf import _Medidor, _quebrar

    medidor = _Medidor()
    texto = "Variante NC_000021.9:g.31659783_31659999delinsACGTACGTACGTACGTACGT com descrição longa\nsegunda linha"
    linhas = _quebrar(texto, 120.0, 9.0, medidor)
    assert all(medidor.largura(linha, 9.0) <= 120.0 for linha in linhas)
    assert "".join(linhas).replace(" ", "") == texto.replace(" ", "").replace("\n", "")
    assert _quebrar("", 120.0, 9.0, medidor) == [""]


def test_pdf_aceita_cifrao_no_texto_e_pagina_listas_longas(tmp_path):
    from ela_preditivo.interface.relatorio_pdf import gerar_pdf

    dados = {
        "versao": "0.1.0",
        "execucao": "0123456789abcdef",
        "gerado_em": "01/01/2026 10:00",
        "aviso_legal": "AVISO de teste.",
        "paciente": {
            "nome": "Caso $a$ \\frac{ $b$",
            "descricao": "custo de $ 10 e $ 20",
            "sexo": "F",
            "idade_atual": "30",
        },
        "entrada": {"n": 2000, "seed": 42, "motor": "numpy"},
        "avisos": [f"Observação número {i}: " + "texto de preenchimento " * 6 for i in range(60)],
        "limitacoes": ["Limitação única."],
        "tem_locus": False,
        "mensagem": "Nenhum lócus de risco utilizável.",
        "relatorio_md": "# Título\n\n## Resultado\n\nTexto com **negrito** e `código`.\n- item de lista\n\n## Outra\n\nfora",
    }
    destino = gerar_pdf(dados, tmp_path, tmp_path / "relatorio.pdf")
    pdf = destino.read_bytes()
    assert pdf.startswith(b"%PDF-") and _paginas(pdf) >= 2
    assert not list(tmp_path.glob(".*.tmp"))
