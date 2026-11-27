"""Testes do modelo de Cox comparativo (`cox.py`).

Verificam que a coorte de regressão é montada a partir da mesma simulação que o resto do artefato, que o Cox
recupera a direção e a ordem correta dos efeitos, que o pressuposto de riscos proporcionais é testado (e
rejeitado, como a teoria prevê sob penetrância incompleta) e que o modelo de cura mista do artefato continua
intacto e mais próximo da curva teórica.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from ela_preditivo import anotacao, cox, genotipo, ingestao, sobrevivencia
from ela_preditivo.monte_carlo import loci_de_vetor, simular_numpy


@pytest.fixture(scope="module")
def resultado(dir_cenarios, curada, parametros):
    """Coorte do cenário 3 (dois lóci dominantes, um de cada genitor): dá variação genotípica para a regressão."""
    regioes = ingestao.carregar_regioes()
    mae = anotacao.anotar(
        ingestao.ler_vcf(dir_cenarios / "cenario_3_mae.vcf", regioes, parametros.filtro_qualidade),
        curada,
        parametros.limiar_repeticoes,
    )
    pai = anotacao.anotar(
        ingestao.ler_vcf(dir_cenarios / "cenario_3_pai.vcf", regioes, parametros.filtro_qualidade),
        curada,
        parametros.limiar_repeticoes,
    )
    vetor = genotipo.vetor_dosagem(mae, pai, parametros, laudo_c9orf72={"mae": 45}, tabela=curada)
    res = simular_numpy(loci_de_vetor(vetor, parametros, sexo="F"), n=12_000, seed=42)
    res.sexo = "F"
    return res


@pytest.fixture(scope="module")
def comparacao(resultado):
    return cox.comparar(resultado, horizonte=90.0)


# ---------------------------------------------------------------------------
# Coorte de regressão
# ---------------------------------------------------------------------------
def test_coorte_de_regressao_usa_a_mesma_simulacao_do_artefato(resultado):
    c = cox.coorte_regressao(resultado, horizonte=90.0)
    assert len(c) == resultado.n
    assert set(c.evento.unique()) <= {0, 1}
    # a duração e o evento têm de coincidir com a coorte que `sobrevivencia` já montava para o combinado
    antiga = sobrevivencia.coorte_sintetica(resultado, 90.0)
    antiga = antiga[antiga.unidade == sobrevivencia.QUALQUER].reset_index(drop=True)
    assert np.allclose(c.duracao.to_numpy(), antiga.duracao.to_numpy())
    assert np.array_equal(c.evento.to_numpy().astype(bool), antiga.evento.to_numpy())


def test_covariaveis_sao_as_dosagens_0_1_2_de_cada_locus(resultado):
    c = cox.coorte_regressao(resultado, horizonte=90.0)
    assert len(c.attrs["covariaveis_dose"]) == len(resultado.loci)
    for col in c.attrs["covariaveis_dose"]:
        assert set(c[col].unique()) <= {0, 1, 2}
    for col in c.attrs["covariaveis_portador"]:
        assert set(c[col].unique()) <= {0, 1}


def test_censura_no_horizonte(resultado):
    c = cox.coorte_regressao(resultado, horizonte=60.0)
    assert c.duracao.max() == pytest.approx(60.0)
    assert (c.loc[c.evento == 0, "duracao"] == 60.0).all()


def test_sem_variacao_genotipica_o_cox_nao_e_identificavel(resultado):
    c = cox.coorte_regressao(resultado, horizonte=90.0)
    col = c.attrs["covariaveis_dose"][0]
    c[col] = 1
    with pytest.raises(ValueError, match="identificável"):
        cox.ajustar_cox(c, covariaveis=[col])


# ---------------------------------------------------------------------------
# Ajuste
# ---------------------------------------------------------------------------
def test_cox_recupera_a_direcao_e_a_ordem_dos_efeitos(comparacao, resultado):
    coef = comparacao["coeficientes"]
    assert (coef.razao_de_riscos_hr > 1).all()  # mais cópias do alelo de risco, mais risco
    assert (coef.hr_ic95_inf > 1).all()  # e o IC 95 % não cruza 1
    assert (coef.valor_p < 1e-10).all()
    # o lócus de maior penetrância precisa ter o maior HR
    pen = {l.rotulo: l.pen_media for l in resultado.loci}
    maior_pen = max(pen, key=pen.get)
    maior_hr = coef.loc[coef.razao_de_riscos_hr.idxmax(), "covariavel"]
    assert maior_hr == cox._nome_covariavel(maior_pen)


def test_concordancia_do_cox_acima_do_acaso(comparacao):
    assert 0.5 < float(comparacao["resumo"].concordancia_cox.iloc[0]) < 1.0


# ---------------------------------------------------------------------------
# Pressuposto de riscos proporcionais
# ---------------------------------------------------------------------------
def test_riscos_proporcionais_sao_rejeitados_sob_penetrancia_incompleta(comparacao):
    """Com fração de cura, a razão de riscos muda ao longo do tempo: Schoenfeld tem de acusar."""
    ph = comparacao["riscos_proporcionais"]
    assert len(ph) >= 1
    assert (ph.valor_p < 0.05).any()
    assert ph.attrs["alguma_rejeitada"] is True
    assert bool(comparacao["resumo"].riscos_proporcionais_rejeitados.iloc[0])


def test_relatorio_nao_apresenta_a_comparacao_como_conclusiva(tmp_path, dir_cenarios):
    from ela_preditivo import pipeline

    r = pipeline.comparar_cox(
        dir_cenarios / "cenario_3_mae.vcf",
        dir_cenarios / "cenario_3_pai.vcf",
        tmp_path / "cox",
        sexo="F",
        n=6_000,
        laudo_c9orf72={"mae": 45},
        base_clinvar=False,
    )
    texto = (tmp_path / "cox" / "relatorio.md").read_text(encoding="utf-8")
    assert "riscos proporcionais" in texto.lower()
    assert "não autoriza" in texto or "não rejeita" in texto
    assert "Limitações desta comparação" in texto
    assert "sintética" in texto
    assert [t["nome"] for t in r["tabelas"]] == [
        "tabela_c1_cox_coeficientes",
        "tabela_c2_riscos_proporcionais",
        "tabela_c3_comparacao_por_estrato",
        "tabela_c4_diferencas_entre_abordagens",
    ]
    assert (tmp_path / "cox" / "figuras" / "figura_c1_comparacao.png").is_file()
    assert (tmp_path / "cox" / "curvas_comparacao.csv").is_file()


# ---------------------------------------------------------------------------
# Comparação com a cura mista
# ---------------------------------------------------------------------------
def test_cura_mista_fica_mais_proxima_da_curva_teorica(comparacao):
    r = comparacao["resumo"].iloc[0]
    assert r.erro_max_medio_cura_mista < r.erro_max_medio_cox
    assert r.estratos_em_que_a_cura_mista_fica_mais_perto >= r.estratos - 1  # o estrato sem evento não é ajustado


def test_cox_nao_representa_risco_zero_no_estrato_sem_alelo_de_risco(comparacao):
    """Diferença estrutural: sem fração de cura, o Cox aplica o risco de base a todos."""
    t = comparacao["por_estrato"]
    sem_risco = t[t.estrato.str.contains("=0,") & t.estrato.str.endswith("=0")]
    assert len(sem_risco) == 1
    linha = sem_risco.iloc[0]
    assert linha.eventos == 0
    assert linha.S_inf_verdadeiro == pytest.approx(1.0)
    assert linha.S_inf_cox < 0.99  # o Cox desce mesmo sem nenhum evento no estrato
    assert linha.erro_max_km == pytest.approx(0.0, abs=1e-9)
    assert "não ajustada" in linha.modelo_mais_proximo_da_verdade


def test_cura_mista_recupera_a_fracao_que_nunca_manifesta(comparacao):
    t = comparacao["por_estrato"].dropna(subset=["S_inf_cura_mista"])
    assert len(t) >= 2
    assert (t.S_inf_cura_mista - t.S_inf_verdadeiro).abs().max() < 0.03


def test_quadro_de_diferencas_e_objetivo_e_completo(comparacao):
    q = cox.diferencas_entre_abordagens(comparacao)
    assert list(q.columns) == ["aspecto", "modelo_de_cura_mista (artefato)", "cox (comparação)"]
    assert len(q) == 6
    texto = " ".join(q.to_numpy().ravel().astype(str)).lower()
    assert "penetrância incompleta" in texto and "riscos proporcionais" in texto


def test_curvas_tem_as_quatro_series_por_estrato(comparacao):
    c = comparacao["curvas"]
    assert {"estrato", "t", "S_verdade", "S_km", "S_cura_mista", "S_cox"} <= set(c.columns)
    for est, g in c.groupby("estrato"):
        assert g.S_verdade.is_monotonic_decreasing
        assert g.S_cox.is_monotonic_decreasing
        assert ((g.S_km >= -1e-9) & (g.S_km <= 1 + 1e-9)).all()


def test_o_modelo_de_cura_mista_do_artefato_nao_foi_alterado(resultado):
    """Garantia de preservação: a Tabela 7 do artefato continua recuperando π, λ e ρ como antes."""
    rec = sobrevivencia.recuperacao_parametros(resultado, 90.0)
    assert "erro_rel_pi" in rec.columns
    assert rec.erro_rel_pi.dropna().max() < 0.10


# ---------------------------------------------------------------------------
# Um só lócus de risco: a razão de riscos não é estimável
# ---------------------------------------------------------------------------
@pytest.fixture(scope="module")
def comparacao_um_locus(dir_cenarios, curada, parametros):
    """Cenário 1 (pai heterozigoto SOD1 p.Ala5Val, mãe selvagem): só há eventos entre os portadores."""
    regioes = ingestao.carregar_regioes()
    mae = anotacao.anotar(
        ingestao.ler_vcf(dir_cenarios / "cenario_1_mae.vcf", regioes, parametros.filtro_qualidade), curada
    )
    pai = anotacao.anotar(
        ingestao.ler_vcf(dir_cenarios / "cenario_1_pai.vcf", regioes, parametros.filtro_qualidade), curada
    )
    vetor = genotipo.vetor_dosagem(mae, pai, parametros, tabela=curada)
    res = simular_numpy(loci_de_vetor(vetor, parametros, sexo="F"), n=8_000, seed=42)
    res.sexo = "F"
    return cox.comparar(res, horizonte=90.0)


def test_com_um_so_locus_a_razao_de_riscos_nao_e_estimavel(comparacao_um_locus):
    """Sem nenhum evento entre os não portadores o coeficiente cresce sem limite (separação completa): a tabela não
    exibe o número em que o ajuste parou, e o teste de riscos proporcionais não é avaliado."""
    coef = comparacao_um_locus["coeficientes"]
    assert len(coef) == 1 and not bool(coef.estimavel.iloc[0])
    assert coef[["razao_de_riscos_hr", "hr_ic95_inf", "hr_ic95_sup", "valor_p"]].isna().all().all()
    assert "não estimável" in coef.interpretacao.iloc[0]
    ph = comparacao_um_locus["riscos_proporcionais"]
    assert ph.valor_p.isna().all() and ph.attrs["avaliadas"] == 0 and ph.attrs["alguma_rejeitada"] is False
    assert "não avaliada" in ph.hipotese_de_riscos_proporcionais.iloc[0]
    r = comparacao_um_locus["resumo"].iloc[0]
    assert r.covariaveis == 1 and r.covariaveis_nao_estimaveis == 1 and not bool(r.riscos_proporcionais_rejeitados)
    quadro = " ".join(cox.diferencas_entre_abordagens(comparacao_um_locus).to_numpy().ravel().astype(str))
    assert "não avaliável" in quadro and "não rejeita riscos proporcionais" not in quadro


def test_com_dois_loci_as_razoes_de_riscos_sao_estimaveis(comparacao):
    assert bool(comparacao["coeficientes"].estimavel.all())
    r = comparacao["resumo"].iloc[0]
    assert r.covariaveis == 2 and r.covariaveis_nao_estimaveis == 0
    assert comparacao["riscos_proporcionais"].attrs["avaliadas"] == 2
    # o erro dos dois modelos é comparado só nos estratos em que a cura mista foi ajustada
    assert r.estratos_comparaveis == r.estratos - 1
    assert r.erro_max_medio_cura_mista < r.erro_max_medio_cox_nos_comparaveis


def test_relatorio_do_cox_segue_o_que_a_tabela_mostra(tmp_path, dir_cenarios):
    import json

    from ela_preditivo import pipeline

    # um só lócus: nada de razão de riscos, nem de teste, nem de "o Cox não zera o risco"
    pipeline.comparar_cox(
        dir_cenarios / "cenario_1_mae.vcf",
        dir_cenarios / "cenario_1_pai.vcf",
        tmp_path / "um",
        n=6_000,
        base_clinvar=False,
        figuras=False,
    )
    texto = (tmp_path / "um" / "relatorio.md").read_text(encoding="utf-8")
    assert "razão de riscos não estimável" in texto and "HR = " not in texto
    assert "O teste de Schoenfeld não se aplica nesta coorte" in texto and "não autoriza" in texto
    assert "O Cox não reproduz o risco nulo" not in texto and "o coeficiente divergiu" in texto
    meta = json.loads((tmp_path / "um" / "metadados.json").read_text(encoding="utf-8"))
    assert len(meta["covariaveis_nao_estimaveis"]) == 1 and meta["riscos_proporcionais_rejeitados"] is False
    # dois lóci: razões de riscos finitas, teste rejeitado e o Cox sem risco nulo no estrato sem alelo
    pipeline.comparar_cox(
        dir_cenarios / "cenario_3_mae.vcf",
        dir_cenarios / "cenario_3_pai.vcf",
        tmp_path / "dois",
        n=6_000,
        laudo_c9orf72={"mae": 45},
        base_clinvar=False,
        figuras=False,
    )
    texto = (tmp_path / "dois" / "relatorio.md").read_text(encoding="utf-8")
    assert texto.count("HR = ") == 2 and "não estimável" not in texto.split("## Tabelas")[0]
    assert "**rejeita**" in texto and "Nos 3 de 4 estratos" in texto
    assert "O Cox não reproduz o risco nulo" in texto and "o coeficiente divergiu" not in texto
