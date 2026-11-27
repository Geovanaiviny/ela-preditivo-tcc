"""Testes da modelagem do C9orf72 por número de repetições (`repeticoes.py`).

Dois compromissos são verificados aqui:

1. **preservação** — a transmissão alelo a alelo reproduz exatamente a P(portador) que a representação por
   dosagem 0/1/2 já entregava, em todos os casos; e, com a antecipação desligada (padrão), nada no artefato muda;
2. **honestidade científica** — o que a literatura não sustenta não é implementado, e sim declarado: a idade de
   início não depende do número de repetições, a instabilidade intergeracional não é modelada, e o alelo
   intermediário é rastreado sem receber risco.
"""

from __future__ import annotations

import numpy as np
import pytest

from ela_preditivo import repeticoes as R
from ela_preditivo.calibracao import carregar_parametros
from ela_preditivo.exato import prob_portador


# ---------------------------------------------------------------------------
# Classificação dos alelos pelo limiar
# ---------------------------------------------------------------------------
def test_limiares_vem_do_yaml(parametros, curada):
    pat, inter = R.limiares(parametros, curada)
    assert (pat, inter) == (30, 24)


@pytest.mark.parametrize(
    "n,classe",
    [(2, "normal"), (23, "normal"), (24, "intermediaria"), (29, "intermediaria"), (30, "risco"), (1000, "risco")],
)
def test_classe_de_cada_alelo_respeita_o_limiar(parametros, curada, n, classe):
    a, _ = R.alelos_do_laudo(n, parametros, curada)
    assert a.classe == classe
    assert a.expandido == (classe == "risco")


def test_laudo_com_um_valor_deixa_o_segundo_alelo_sem_contagem(parametros, curada):
    """Não se inventa número para o alelo que o laudo não dimensionou."""
    a1, a2 = R.alelos_do_laudo(45, parametros, curada)
    assert a1.repeticoes == 45 and a1.expandido
    assert a2.repeticoes is None and a2.classe == "normal" and not a2.expandido


def test_laudo_ausente_da_dois_alelos_normais_sem_contagem(parametros, curada):
    a1, a2 = R.alelos_do_laudo(None, parametros, curada)
    assert (a1.repeticoes, a2.repeticoes) == (None, None)
    assert R.dosagem((a1, a2)) == 0


def test_mais_de_dois_alelos_e_recusado(parametros, curada):
    with pytest.raises(ValueError, match="no máximo 2 alelos"):
        R.alelos_do_laudo((10, 20, 30), parametros, curada)


# ---------------------------------------------------------------------------
# Preservação: equivalência com a representação por dosagem
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "mae,pai",
    [
        (45, None),
        ((45, 2), None),
        ((45, 38), None),
        (45, 60),
        (None, None),
        (27, None),
        ((27, 45), None),
        (29, 30),
        ((60, 60), (45, 2)),
    ],
)
def test_transmissao_alelo_a_alelo_reproduz_a_formula_de_dosagem(parametros, curada, mae, pai):
    am = R.alelos_do_laudo(mae, parametros, curada)
    ap = R.alelos_do_laudo(pai, parametros, curada)
    eq = R.teste_equivalencia_com_dosagem(am, ap)
    assert eq["equivalente"], eq
    assert eq["p_portador_alelo_a_alelo"] == pytest.approx(
        prob_portador(R.dosagem(am), R.dosagem(ap), "dominante"), abs=1e-12
    )


def test_distribuicao_soma_um_e_cobre_os_genotipos(parametros, curada):
    am = R.alelos_do_laudo((45, 27), parametros, curada)
    ap = R.alelos_do_laudo(None, parametros, curada)
    d = R.distribuicao_transmissao(am, ap)
    assert d.probabilidade.sum() == pytest.approx(1.0)
    assert set(d.alelos_expandidos) == {0, 1}
    assert d.loc[d.portador, "probabilidade"].sum() == pytest.approx(0.5)


def test_monte_carlo_concorda_com_a_distribuicao_exata(parametros, curada):
    am = R.alelos_do_laudo((45, 27), parametros, curada)
    ap = R.alelos_do_laudo(None, parametros, curada)
    exato = R.resumo_transmissao(am, ap)
    mc = R.simular_transmissao(am, ap, n=100_000, seed=7)
    ep = np.sqrt(0.25 / 100_000)
    assert abs(mc.portador.mean() - exato["p_portador_alelo_a_alelo"]) < 4 * ep


# ---------------------------------------------------------------------------
# Ganho informativo: alelos intermediários
# ---------------------------------------------------------------------------
def test_alelo_intermediario_e_rastreado_mas_nao_vira_risco(parametros, curada):
    """A dosagem 0/1/2 descarta um alelo de 27 repetições; a modelagem por repetições o informa."""
    am = R.alelos_do_laudo(27, parametros, curada)
    ap = R.alelos_do_laudo(None, parametros, curada)
    r = R.resumo_transmissao(am, ap)
    assert R.dosagem(am) == 0  # a dosagem não o vê
    assert r["p_portador_alelo_a_alelo"] == 0.0  # e ele não gera risco
    assert r["p_apenas_alelo_intermediario"] == pytest.approx(0.5)  # mas é rastreado e informado


def test_tabela_de_alelos_marca_o_que_conta_como_risco(parametros, curada):
    t = R.tabela_alelos({"mae": (45, 27)}, parametros, curada)
    assert len(t) == 4  # dois alelos por genitor
    mae = t[t.genitor == "mãe"]
    assert list(mae.conta_como_risco) == [True, False]
    assert "intermediária" in list(mae.classe)
    assert t.attrs["limiar_patogenico"] == 30


# ---------------------------------------------------------------------------
# Antecipação
# ---------------------------------------------------------------------------
def test_antecipacao_vem_desligada_e_nao_muda_nada(parametros):
    a = R.parametros_antecipacao(parametros)
    assert a["configurado"] and not a["ativo"]
    assert a["deslocamento_anos"] == 0.0
    assert a["confirmar"] is True
    assert "VAN MOSSEVELDE" in a["citacao"]
    base = parametros.genes["C9orf72"].distribuicao_sexo("F")
    com = R.distribuicao_com_antecipacao(parametros, "F")
    assert com.mediana == pytest.approx(base.mediana)  # desligada: distribuição idêntica


def test_antecipacao_quando_ativada_adianta_o_inicio(parametros):
    """Ativar o bloco no YAML desloca a idade de início para baixo, na magnitude publicada."""
    import copy

    par = copy.deepcopy(parametros)
    par.genes["C9orf72"].extras["antecipacao"] = {**par.genes["C9orf72"].extras["antecipacao"], "ativo": True}
    a = R.parametros_antecipacao(par)
    assert a["ativo"] and a["deslocamento_anos"] == pytest.approx(-a["anos_por_geracao"])
    base = parametros.genes["C9orf72"].distribuicao_sexo("F")
    com = R.distribuicao_com_antecipacao(par, "F")
    assert com.mediana == pytest.approx(base.mediana - a["anos_por_geracao"], abs=1e-9)


def test_efeito_antecipacao_mostra_os_dois_cenarios(parametros):
    t = R.efeito_antecipacao(parametros, "F")
    assert len(t) == 2
    assert t.idade_mediana_anos.iloc[1] < t.idade_mediana_anos.iloc[0]
    assert t.ativo.iloc[0] is np.True_ or t.ativo.iloc[0] is True  # o cenário vigente é o sem antecipação


def test_antecipacao_nao_altera_o_risco_vitalicio(parametros):
    """Antecipação desloca quando, não quanto: a penetrância e o risco vitalício ficam iguais."""
    import copy

    par = copy.deepcopy(parametros)
    par.genes["C9orf72"].extras["antecipacao"] = {**par.genes["C9orf72"].extras["antecipacao"], "ativo": True}
    assert par.genes["C9orf72"].pen_media == pytest.approx(parametros.genes["C9orf72"].pen_media)
    com = R.distribuicao_com_antecipacao(par, "F")
    assert float(com.cdf(200.0)) == pytest.approx(1.0, abs=1e-6)  # G(∞) continua 1; o nível vem de π


# ---------------------------------------------------------------------------
# Limitações declaradas
# ---------------------------------------------------------------------------
def test_relatorio_de_limitacoes_cobre_os_cinco_aspectos(parametros):
    t = R.relatorio_limitacoes(parametros, {"mae": 45})
    assert len(t) == 5
    aspectos = set(t.aspecto)
    assert aspectos == {
        "número de repetições",
        "limiar de expansão",
        "idade de início em função do tamanho da repetição",
        "instabilidade intergeracional",
        "antecipação",
    }
    texto = " ".join(t.to_numpy().ravel().astype(str))
    assert "não modelada" in texto
    assert "FOURNIER" in texto and "IACOANGELI" in texto and "VAN MOSSEVELDE" in texto
    assert "estável na transmissão" in texto


def test_sem_laudo_o_relatorio_diz_que_falta_a_contagem(parametros):
    t = R.relatorio_limitacoes(parametros, None)
    linha = t[t.aspecto == "número de repetições"].iloc[0]
    assert "ausente" in linha.situacao


# ---------------------------------------------------------------------------
# Integração no pipeline (aditiva)
# ---------------------------------------------------------------------------
def test_executar_acrescenta_as_tabelas_de_repeticoes_quando_ha_laudo(tmp_path, dir_cenarios):
    from ela_preditivo import pipeline

    r = pipeline.executar(
        dir_cenarios / "cenario_3_mae.vcf",
        dir_cenarios / "cenario_3_pai.vcf",
        tmp_path / "com",
        sexo="F",
        n=1_000,
        motor="numpy",
        laudo_c9orf72={"mae": (45, 2)},
        base_clinvar=False,
        figuras=False,
    )
    nomes = {t["nome"] for t in r["tabelas"]}
    assert {"tabela_11_alelos_c9orf72", "tabela_12_transmissao_c9orf72", "tabela_13_limitacoes_c9orf72"} <= nomes
    texto = (tmp_path / "com" / "relatorio.md").read_text(encoding="utf-8")
    assert "Transmissão do C9orf72 por número de repetições" in texto
    assert "Antecipação desligada" in texto
    assert "não é modelada como função do número de repetições" in texto


def test_sem_laudo_o_relatorio_nao_ganha_as_tabelas_de_repeticoes(tmp_path, dir_cenarios):
    from ela_preditivo import pipeline

    r = pipeline.executar(
        dir_cenarios / "cenario_1_mae.vcf",
        dir_cenarios / "cenario_1_pai.vcf",
        tmp_path / "sem",
        sexo="F",
        n=1_000,
        motor="numpy",
        base_clinvar=False,
        figuras=False,
    )
    nomes = {t["nome"] for t in r["tabelas"]}
    assert not any(n.endswith("_c9orf72") for n in nomes)


def test_os_numeros_do_artefato_nao_mudaram_com_a_nova_modelagem(tmp_path, dir_cenarios):
    """Preservação: o cenário 3 continua dando P(portador) 0,5 por lócus e 0,75 combinado."""
    from ela_preditivo import pipeline

    r = pipeline.executar(
        dir_cenarios / "cenario_3_mae.vcf",
        dir_cenarios / "cenario_3_pai.vcf",
        tmp_path / "p",
        sexo="F",
        n=2_000,
        motor="numpy",
        laudo_c9orf72={"mae": 45},
        base_clinvar=False,
        figuras=False,
    )
    assert set(r["resumo"].p_portador_exato) == {0.5}
    assert r["combinado"]["p_portador_qualquer_exato"] == pytest.approx(0.75)
    assert r["combinado"]["p_manifesta_qualquer_exato"] == pytest.approx(0.3909, abs=1e-3)


def test_antecipacao_ativa_no_yaml_nao_entra_nas_estimativas_e_o_relatorio_o_diz(tmp_path, dir_cenarios):
    """O parâmetro de antecipação é registrado, não aplicado: com `ativo: true` as idades de início são as mesmas, e
    nem o relatório nem a Tabela 13 afirmam um deslocamento que o cálculo não fez."""
    import yaml

    from ela_preditivo import pipeline
    from ela_preditivo.calibracao import CAMINHO_PADRAO

    cfg = yaml.safe_load(CAMINHO_PADRAO.read_text(encoding="utf-8"))
    cfg["genes"]["C9orf72"]["antecipacao"]["ativo"] = True
    ativo = tmp_path / "antecipacao_ativa.yaml"
    ativo.write_text(yaml.safe_dump(cfg, allow_unicode=True), encoding="utf-8")

    def executar(nome, config):
        return pipeline.executar(
            dir_cenarios / "cenario_2_mae.vcf",
            dir_cenarios / "cenario_2_pai.vcf",
            tmp_path / nome,
            sexo="F",
            n=1_000,
            motor="numpy",
            laudo_c9orf72={"mae": 45},
            base_clinvar=False,
            figuras=False,
            config=config,
        )

    padrao, com = executar("padrao", None), executar("ativa", ativo)
    assert com["resumo"].idade_mediana_exata.iloc[0] == padrao["resumo"].idade_mediana_exata.iloc[0]
    assert com["resumo"].idade_mediana_mc.iloc[0] == padrao["resumo"].idade_mediana_mc.iloc[0]
    texto = (tmp_path / "ativa" / "relatorio.md").read_text(encoding="utf-8")
    assert "o deslocamento não é aplicado às estimativas" in texto and "é adiantada" not in texto
    linha = R.relatorio_limitacoes(carregar_parametros(ativo), {"mae": 45}).set_index("aspecto").loc["antecipação"]
    assert "sem efeito nas estimativas" in linha.situacao and "não aplicam o deslocamento" in linha.o_que_o_artefato_faz
    desligada = R.relatorio_limitacoes(carregar_parametros(), {"mae": 45}).set_index("aspecto").loc["antecipação"]
    assert "DESLIGADO" in desligada.situacao and "não aplicam o deslocamento" in desligada.o_que_o_artefato_faz


def test_relatorio_traz_a_antecipacao_como_cenario_comparativo(tmp_path, dir_cenarios):
    """Com laudo, o relatório ganha a tabela da idade de início com e sem antecipação. É comparação: a linha sem
    antecipação é a que as estimativas usam, e coincide com a idade mediana da Tabela 3."""
    import pandas as pd

    from ela_preditivo import pipeline

    r = pipeline.executar(
        dir_cenarios / "cenario_2_mae.vcf",
        dir_cenarios / "cenario_2_pai.vcf",
        tmp_path / "c2",
        sexo="F",
        n=1_000,
        motor="numpy",
        laudo_c9orf72={"mae": 45},
        base_clinvar=False,
        figuras=False,
    )
    assert "tabela_13b_antecipacao_c9orf72" in {t["nome"] for t in r["tabelas"]}
    t = pd.read_csv(tmp_path / "c2" / "tabelas" / "tabela_13b_antecipacao_c9orf72.csv")
    assert len(t) == 2 and list(t.usado_nas_estimativas) == [True, False]
    anos = R.parametros_antecipacao(carregar_parametros())["anos_por_geracao"]
    assert t.idade_mediana_anos.iloc[0] - t.idade_mediana_anos.iloc[1] == pytest.approx(anos, abs=0.01)
    assert t.idade_mediana_anos.iloc[0] == pytest.approx(r["resumo"].idade_mediana_exata.iloc[0], abs=0.01)
    texto = (tmp_path / "c2" / "relatorio.md").read_text(encoding="utf-8")
    assert "Tabela 13b" in texto and "cenário comparativo" in texto
    # sem laudo não há seção do C9orf72 nem a tabela de antecipação
    r = pipeline.executar(
        dir_cenarios / "cenario_1_mae.vcf",
        dir_cenarios / "cenario_1_pai.vcf",
        tmp_path / "c1",
        n=500,
        motor="numpy",
        base_clinvar=False,
        figuras=False,
    )
    assert "tabela_13b_antecipacao_c9orf72" not in {t["nome"] for t in r["tabelas"]}
