"""Testes da validação estatística (`validacao.py`).

Os estimadores com censura são conferidos contra casos de resposta conhecida (sem censura, preditor perfeito,
preditor aleatório) antes de serem aplicados à coorte sintética; depois verifica-se que, com o modelo
corretamente especificado, a calibração, a cobertura e a divergência caem onde a teoria manda.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from ela_preditivo import validacao as V
from ela_preditivo.exato import prob_portador


@pytest.fixture(scope="module")
def coorte(parametros):
    return V.gerar_coorte(parametros, n=8_000, sexo="F", seed=20261123)


# ---------------------------------------------------------------------------
# Estimadores, contra casos de resposta conhecida
# ---------------------------------------------------------------------------
def test_brier_sem_censura_reduz_ao_brier_comum():
    rng = np.random.default_rng(1)
    risco = rng.uniform(0.1, 0.9, 400)
    evento_ate_tau = rng.random(400) < risco
    tempo = np.where(evento_ate_tau, 5.0, 20.0)  # evento antes de tau = 10; senão sobrevive além
    r = V.brier_ipcw(tempo, np.ones(400, bool) & evento_ate_tau | ~evento_ate_tau & False, risco, 10.0)
    # sem censura, Ĝ ≡ 1 e o Brier é a média de (y − p)²
    esperado = float(np.mean((evento_ate_tau.astype(float) - risco) ** 2))
    assert r["brier"] == pytest.approx(esperado, rel=1e-9)


def test_auc_sem_censura_coincide_com_mann_whitney():
    rng = np.random.default_rng(2)
    n = 300
    caso = rng.random(n) < 0.3
    risco = rng.uniform(0, 1, n) + 0.6 * caso  # casos têm risco maior, em média
    tempo = np.where(caso, 4.0, 15.0)
    evento = caso.copy()
    a = V.auc_dependente_tempo(tempo, evento, risco, 10.0)
    rc, rk = risco[caso][:, None], risco[~caso][None, :]
    mw = float(((rc > rk).astype(float) + 0.5 * (rc == rk)).mean())
    assert a["auc"] == pytest.approx(mw, rel=1e-9)
    assert 0.5 < a["auc"] <= 1.0


def test_c_index_perfeito_e_aleatorio():
    rng = np.random.default_rng(3)
    tempo = rng.uniform(1, 90, 500)
    evento = np.ones(500, bool)
    assert V.c_index(tempo, evento, -tempo) == pytest.approx(1.0)  # risco maior => evento antes
    assert V.c_index(tempo, evento, rng.random(500)) == pytest.approx(0.5, abs=0.06)


def test_ipcw_corrige_o_vies_da_censura():
    """Com censura independente, ignorá-la enviesa o Brier; o IPCW recupera o valor sem censura."""
    rng = np.random.default_rng(4)
    n = 20_000
    tau, p = 10.0, 0.3
    evento_real = rng.random(n) < p
    t_evento = np.where(evento_real, rng.uniform(0, tau, n), rng.uniform(tau, 40, n))
    c = rng.uniform(2, 40, n)
    tempo, evento = np.minimum(t_evento, c), (t_evento <= c)
    risco = np.full(n, p)
    com_ipcw = V.brier_ipcw(tempo, evento, risco, tau)["brier"]
    sem_censura = float(np.mean(((t_evento <= tau).astype(float) - p) ** 2))
    assert com_ipcw == pytest.approx(sem_censura, abs=0.02)


# ---------------------------------------------------------------------------
# Coorte de validação
# ---------------------------------------------------------------------------
def test_coorte_reproduz_as_frequencias_preditas_por_configuracao(coorte):
    """Modelo bem especificado: a frequência de manifestação observada bate com o risco predito da configuração."""
    g = coorte.dados.groupby("configuracao").agg(
        predito=("risco_vitalicio_predito", "first"), observado=("manifesta_verdadeiro", "mean"), n=("evento", "size")
    )
    for linha in g.itertuples():
        ep = np.sqrt(max(linha.predito * (1 - linha.predito), 1e-9) / linha.n)
        assert abs(linha.observado - linha.predito) < 4 * ep + 0.005, linha


def test_familia_sem_variante_tem_risco_zero_e_nenhum_evento(coorte):
    sem = coorte.dados[coorte.dados.configuracao.str.startswith("6")]
    assert (sem.risco_vitalicio_predito == 0).all()
    assert not sem.evento.any() and not sem.manifesta_verdadeiro.any()


def test_coorte_e_reprodutivel_por_semente(parametros):
    a = V.gerar_coorte(parametros, n=500, sexo="F", seed=11).dados
    b = V.gerar_coorte(parametros, n=500, sexo="F", seed=11).dados
    pd.testing.assert_frame_equal(a, b)


def test_quem_nao_manifesta_nao_recebe_idade_de_inicio(coorte):
    d = coorte.dados
    assert d.loc[~d.manifesta_verdadeiro, "inicio_verdadeiro"].isna().all()
    assert (d.loc[d.evento, "tempo"] == d.loc[d.evento, "inicio_verdadeiro"]).all()
    assert (d.loc[~d.evento, "tempo"] >= 0).all()


# ---------------------------------------------------------------------------
# 1. Calibração
# ---------------------------------------------------------------------------
def test_calibracao_boa_quando_o_modelo_esta_correto(coorte):
    r = V.calibracao(coorte, taus=(70.0, 90.0), n_faixas=5)
    bs = r["brier"]
    assert (bs.brier < bs.brier_modelo_nulo).all()  # o modelo supera não personalizar nada
    assert (bs.escore_de_habilidade_ipa > 0).all()
    assert (bs.erro_max_calibracao < 0.05).all()  # desvio máximo entre faixas, em probabilidade
    cal = r["curva_calibracao"]
    # o risco predito só depende da configuração familiar: uma faixa por configuração, em cada horizonte
    assert len(cal) == 2 * len(V.CONFIGURACOES_TCC)
    assert set(cal.configuracoes) == {rotulo for rotulo, _ in V.CONFIGURACOES_TCC}
    assert (cal.groupby("tau").n.sum() == len(coorte.dados)).all()
    # o observado precisa crescer com o predito (calibração monótona)
    for tau in cal.tau.unique():
        c = cal[cal.tau == tau].sort_values("risco_predito_medio")
        assert (c.observado_km.diff().dropna() > -0.02).all()


def test_curva_de_calibracao_nao_depende_da_ordem_dos_descendentes(coorte):
    """As faixas saem do valor do risco predito, e não da posição de cada descendente na coorte: embaralhar as linhas
    não muda a curva nem o erro de calibração. Com faixas de mesmo tamanho sobre valores empatados, mudava."""
    embaralhada = V.CoorteValidacao(
        dados=coorte.dados.sample(frac=1.0, random_state=11).reset_index(drop=True),
        curvas_preditas=coorte.curvas_preditas,
        t=coorte.t,
        por_gene=coorte.por_gene,
        parametros=coorte.parametros,
        sexo=coorte.sexo,
        horizonte=coorte.horizonte,
    )
    a, b = V.calibracao(coorte, taus=(60.0, 90.0)), V.calibracao(embaralhada, taus=(60.0, 90.0))
    pd.testing.assert_frame_equal(a["curva_calibracao"], b["curva_calibracao"], check_exact=False, rtol=1e-9)
    assert np.allclose(a["brier"].erro_max_calibracao, b["brier"].erro_max_calibracao)


def test_faixas_de_mesmo_tamanho_quando_o_risco_tem_muitos_valores():
    risco = np.linspace(0.0, 1.0, 1_000)
    faixas = V._faixas_de_risco(risco, 5)
    assert [len(f) for f in faixas] == [200] * 5
    assert all(risco[f].max() < risco[g].min() for f, g in zip(faixas, faixas[1:]))


def test_brier_e_calibracao_sao_coisas_diferentes(coorte):
    """Um preditor constante igual à incidência é bem calibrado em média mas não discrimina."""
    d = coorte.dados
    tempo, evento = d.tempo.to_numpy(), d.evento.to_numpy()
    const = np.full(len(d), float(d.manifesta_verdadeiro.mean()))
    assert V.brier_ipcw(tempo, evento, const, 90.0)["brier"] > 0
    assert V.c_index(tempo, evento, const) == pytest.approx(0.5, abs=1e-9)


# ---------------------------------------------------------------------------
# 2. Discriminação
# ---------------------------------------------------------------------------
def test_discriminacao_acima_do_acaso_e_auc_em_10_e_20_anos(coorte):
    r = V.discriminacao(coorte)
    assert 0.5 < float(r["global"].valor.iloc[0]) < 1.0
    d = r["por_landmark"]
    aucs = d[d.metrica.str.startswith("AUC")]
    assert set(aucs.janela_anos.unique()) == {10, 20}  # os dois horizontes pedidos
    assert (aucs.valor > 0.5).all() and (aucs.valor <= 1.0).all()
    assert (aucs.eventos > 0).all()  # o desenho de landmark não deixa a janela vazia


# ---------------------------------------------------------------------------
# 3. Erro da idade de início
# ---------------------------------------------------------------------------
def test_mae_por_gene_exclui_curados_e_censurados_sem_inventar_idade(coorte):
    m = V.erro_idade_inicio(coorte).set_index("gene")
    assert set(m.index) == {"SOD1", "C9orf72", "TARDBP", "FUS"}
    for gene, linha in m.iterrows():
        assert linha.n_avaliados < linha.n_em_risco_no_gene
        assert linha.n_nao_manifestam_excluidos > 0
        assert linha.n_avaliados + linha.n_censurados_antes_do_inicio_excluidos == linha.n_todos_que_manifestam
        assert "não se atribui idade de início fictícia" in linha.tratamento_dos_excluidos
        assert 0 < linha.mae_anos < 40


def test_sem_selecao_por_censura_o_vies_da_idade_predita_e_pequeno(coorte):
    """A idade predita é a mediana de G(t); sobre todos que manifestam o viés tem de ser de poucos anos."""
    m = V.erro_idade_inicio(coorte)
    assert m.vies_anos_sem_selecao_por_censura.abs().max() < 4.0
    # a censura corta os inícios tardios, então o viés aparente (só nos observados) é maior
    assert (m.vies_anos >= m.vies_anos_sem_selecao_por_censura - 1e-9).all()


# ---------------------------------------------------------------------------
# 4. Cobertura
# ---------------------------------------------------------------------------
def test_cobertura_dos_intervalos_fica_proxima_de_95(parametros):
    r = V.cobertura_intervalos(parametros, repeticoes=1_500, n=50_000, sexo="F", seed=99)
    res = r["resumo"]
    assert len(res) == 3
    for linha in res.itertuples():
        assert abs(linha.cobertura_observada - 0.95) < 4 * linha.ep_mc_da_cobertura, linha.objeto
    assert (r["cobertura_por_idade"].cobertura_pontual > 0.90).all()


def test_banda_estreita_demais_com_poucos_sorteios_reduz_a_cobertura(parametros):
    """A banda publicada é ela própria estimada: com N pequeno cobre menos que o nominal."""
    r = V.cobertura_intervalos(parametros, repeticoes=3_000, sexo="F", seed=5, ns_banda=(200, 100_000))
    d = r["cobertura_por_n"].set_index("n_sorteios_da_banda")
    assert d.loc[200, "cobertura_observada"] < d.loc[100_000, "cobertura_observada"]


# ---------------------------------------------------------------------------
# 5. Divergência entre curvas
# ---------------------------------------------------------------------------
def test_divergencia_pequena_quando_o_modelo_gera_os_dados(coorte):
    d = V.divergencia_curvas(coorte)
    curvas = d[~d.unidade.str.startswith("idade de início")]
    assert (curvas.ks_sup_dif_F < 0.05).all()  # ≤ 5 pontos percentuais de discrepância máxima
    idades = d[d.unidade.str.startswith("idade de início")]
    assert (idades.wasserstein_anos < 5.0).all()  # menos de 5 anos de deslocamento médio
    assert (idades.valor_p_ks > 0.001).all()  # sem rejeição grosseira da aderência
    assert (idades.mediana_simulada - idades.mediana_teorica).abs().max() < 5.0


# ---------------------------------------------------------------------------
# 6. Robustez e tornado
# ---------------------------------------------------------------------------
def test_sem_erro_injetado_o_risco_nao_muda(parametros):
    r = V.robustez_entrada(parametros, taxas_fn=(0.0,), taxas_fp=(0.0,), repeticoes=20, sexo="F")
    linha = r.iloc[0]
    assert linha.risco_vitalicio_medio == pytest.approx(linha.risco_vitalicio_sem_erro)
    assert linha.desvio_padrao == 0 and linha.erros_fn_injetados == 0 and linha.erros_fp_injetados == 0


def test_falso_negativo_derruba_o_risco_de_forma_monotona(parametros):
    r = V.robustez_entrada(parametros, taxas_fn=(0.0, 0.1, 0.3), taxas_fp=(0.0,), repeticoes=800, sexo="F", seed=31)
    v = r.sort_values("taxa_falso_negativo").risco_vitalicio_medio.to_numpy()
    assert v[0] > v[1] > v[2]


def test_falso_negativo_pesa_mais_que_falso_positivo(parametros):
    """Deixar de ver uma variante que existe muda mais o risco do que inventar uma que não existe."""
    r = V.robustez_entrada(parametros, taxas_fn=(0.0, 0.2), taxas_fp=(0.0, 0.2), repeticoes=800, sexo="F", seed=32)
    so_fn = r[(r.taxa_falso_negativo == 0.2) & (r.taxa_falso_positivo == 0.0)].iloc[0]
    so_fp = r[(r.taxa_falso_negativo == 0.0) & (r.taxa_falso_positivo == 0.2)].iloc[0]
    assert abs(so_fn.variacao_relativa) > abs(so_fp.variacao_relativa)
    assert so_fn.variacao_relativa < 0 < so_fp.variacao_relativa


def test_tornado_usa_as_faixas_publicadas_e_ordena_por_amplitude(parametros):
    t = V.tornado(parametros, sexo="F")
    assert t.amplitude.is_monotonic_decreasing
    # a linha da penetrância de um gene tem de reproduzir exatamente o IC 95 % publicado no YAML
    linha = t[t.parametro == "penetrância de SOD1"].iloc[0]
    lo, hi = parametros.genes["SOD1"].pen_ic95
    assert (linha.extremo_inferior, linha.extremo_superior) == (round(lo, 3), round(hi, 3))
    # e o risco no extremo tem de bater com a fórmula exata
    pc = prob_portador(0, 1, "dominante")
    pc9 = prob_portador(1, 0, "dominante")
    esperado = 1 - (1 - pc * lo) * (1 - pc9 * parametros.genes["C9orf72"].pen_media)
    assert linha.risco_no_inferior == pytest.approx(esperado, abs=5e-4)
    assert all(t.fonte_da_faixa.str.len() > 0)  # toda faixa tem citação


def test_tornado_registra_o_efeito_do_sexo_na_idade_e_nao_no_risco(parametros):
    t = V.tornado(parametros, sexo="F")
    sexo = t[t.parametro.str.startswith("sexo do descendente")]
    assert len(sexo) == 1 and sexo.iloc[0].parametro.endswith("(C9orf72)")  # só o C9orf72 tem efeito documentado
    assert sexo.iloc[0].amplitude == 0.0
    assert sexo.iloc[0].amplitude_idade_mediana_anos == pytest.approx(2.0, abs=0.01)


# ---------------------------------------------------------------------------
# Integração: pipeline.validar
# ---------------------------------------------------------------------------
def test_pipeline_validar_grava_tabelas_figuras_e_relatorio(tmp_path, parametros):
    from ela_preditivo import pipeline

    r = pipeline.validar(tmp_path / "val", n=4_000, sexo="F", seed=7, repeticoes_cobertura=200, repeticoes_robustez=40)
    esperadas = [
        "tabela_v1_brier",
        "tabela_v2_curva_calibracao",
        "tabela_v3_discriminacao",
        "tabela_v4_erro_idade_inicio",
        "tabela_v5_cobertura",
        "tabela_v5b_cobertura_por_n",
        "tabela_v6_divergencia_curvas",
        "tabela_v7_robustez_entrada",
        "tabela_v8_tornado",
    ]
    assert [t["nome"] for t in r["tabelas"]] == esperadas
    for nome in esperadas:
        assert (tmp_path / "val" / "tabelas" / f"{nome}.csv").is_file()
        assert (tmp_path / "val" / "tabelas" / f"{nome}.md").is_file()
    assert len(r["figuras"]) == 5
    for f in r["figuras"]:
        assert f["png"].endswith(".png") and (tmp_path / "val" / "figuras").joinpath(f["png"].split("/")[-1]).is_file()
    texto = (tmp_path / "val" / "relatorio.md").read_text(encoding="utf-8")
    for termo in ("Brier", "C-index", "Cobertura", "tornado", "sintética", "Não constitui diagnóstico"):
        assert termo in texto
    assert (tmp_path / "val" / "coorte_validacao.csv").is_file()
    assert (tmp_path / "val" / "metadados.json").is_file()
    # a nota da Tabela V5b sai do diagnóstico de cada linha, e não de uma tendência suposta
    nota = (tmp_path / "val" / "tabelas" / "tabela_v5b_cobertura_por_n.md").read_text(encoding="utf-8")
    por_n = r["cobertura"]["cobertura_por_n"]
    if por_n.diagnostico.str.startswith("compatível").all():
        assert "todas compatíveis com 95 %" in nota and "ficaram fora de 2 erros padrão" not in nota
    else:
        assert "ficaram fora de 2 erros padrão" in nota and "todas compatíveis com 95 %" not in nota


def test_validar_e_reprodutivel_por_semente(parametros):
    a = V.validar(parametros, n=1_500, seed=3, repeticoes_cobertura=100, repeticoes_robustez=20)
    b = V.validar(parametros, n=1_500, seed=3, repeticoes_cobertura=100, repeticoes_robustez=20)
    pd.testing.assert_frame_equal(a["brier"], b["brier"])
    pd.testing.assert_frame_equal(a["tornado"], b["tornado"])


def test_mae_ipcw_recupera_a_verdade_quando_a_censura_corta_inicios_tardios(parametros):
    """A ponderação por 1/Ĝ(t) deve aproximar o MAE observado do MAE sobre todos os que manifestam.

    É o teste da própria correção de censura: sem ela o viés aparece inflado, porque a censura à direita
    remove justamente os inícios tardios. Compara-se a coluna IPCW (calculável em dados reais) com a coluna
    sobre a verdade sintética completa (não calculável fora de simulação).
    """
    c = V.gerar_coorte(parametros, n=20000, sexo="F", seed=20261123)
    df = V.erro_idade_inicio(c).set_index("gene")
    for gene in ("SOD1", "C9orf72", "TARDBP"):
        l = df.loc[gene]
        # o viés bruto é inflado pela seleção; a IPCW traz de volta para perto da verdade
        assert abs(l.vies_anos) > abs(l.vies_anos_ipcw)
        assert abs(l.vies_anos_ipcw - l.vies_anos_sem_selecao_por_censura) < 1.0
        assert abs(l.mae_anos_ipcw - l.mae_anos_sem_selecao_por_censura) < 0.5
