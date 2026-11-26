"""Testes da reconstrução de linhagem a partir de parentes (`linhagem.py`).

Dois compromissos:

1. **preservação** — com mãe e pai, tudo continua exatamente como antes (delegação a `genotipo.vetor_dosagem`,
   τ implícito = dosagem/2, mesmos números);
2. **correção da marginalização** — τ reproduz a conta exata em cada configuração de parentes, e o resultado
   coincide com uma simulação direta do pedigree de duas gerações.
"""

from __future__ import annotations

import numpy as np
import pytest

from ela_preditivo import anotacao, genotipo, ingestao, linhagem as L
from ela_preditivo.exato import cpt_segregacao, cpt_segregacao_tau, prob_portador, prob_portador_tau
from ela_preditivo.monte_carlo import loci_de_vetor, simular_numpy


@pytest.fixture(scope="module")
def anotados(dir_cenarios, curada, parametros):
    """Quadros anotados dos cenários usados aqui, já passados por ingestão e anotação."""
    regioes = ingestao.carregar_regioes()

    def ler(nome):
        return anotacao.anotar(
            ingestao.ler_vcf(dir_cenarios / nome, regioes, parametros.filtro_qualidade),
            curada,
            parametros.limiar_repeticoes,
        )

    return {
        "c1_mae": ler("cenario_1_mae.vcf"),  # selvagem
        "c1_pai": ler("cenario_1_pai.vcf"),  # heterozigoto SOD1 p.Ala5Val
        "c3_mae": ler("cenario_3_mae.vcf"),
        "c3_pai": ler("cenario_3_pai.vcf"),
    }


def _vetor(familiares, parametros, curada):
    return L.vetor_linhagens(familiares, parametros, curada)


# ---------------------------------------------------------------------------
# Fórmulas de τ
# ---------------------------------------------------------------------------
def test_tau_generaliza_a_cpt_sem_mudar_o_caso_conhecido():
    for dm in (0, 1, 2):
        for df in (0, 1, 2):
            assert np.allclose(cpt_segregacao(dm, df), cpt_segregacao_tau(dm / 2, df / 2))
            for h in ("dominante", "recessiva"):
                assert prob_portador(dm, df, h) == pytest.approx(prob_portador_tau(dm / 2, df / 2, h))


def test_tau_fora_do_intervalo_e_recusado():
    with pytest.raises(ValueError, match="probabilidade de transmissão inválida"):
        cpt_segregacao_tau(1.5, 0.0)


def test_cpt_com_tau_continua_sendo_distribuicao():
    for tm in (0.0, 0.25, 0.5, 1.0):
        for tf in (0.0, 0.25, 0.5, 1.0):
            assert cpt_segregacao_tau(tm, tf).sum() == pytest.approx(1.0)


# ---------------------------------------------------------------------------
# Parentescos e prioridade
# ---------------------------------------------------------------------------
def test_todo_parentesco_pertence_a_uma_linhagem():
    assert {v[0] for v in L.PARENTESCOS.values()} == {"materna", "paterna"}
    assert {k for k, v in L.PARENTESCOS.items() if v[2] == 1} == {"mae", "pai"}
    assert all(v[3] == 0.5 for v in L.PARENTESCOS.values() if v[2] == 2)


def test_parentesco_desconhecido_e_recusado(anotados):
    with pytest.raises(L.ErroLinhagem, match="parentesco desconhecido"):
        L.Familiar("primo", anotados["c1_mae"])


def test_dois_arquivos_do_mesmo_parentesco_sao_recusados(anotados):
    fams = [L.Familiar("mae", anotados["c1_mae"]), L.Familiar("mae", anotados["c1_mae"])]
    with pytest.raises(L.ErroLinhagem, match="mesmo parentesco"):
        L.resolver_fontes(fams)


def test_genitor_tem_prioridade_e_os_avos_sao_ignorados(anotados):
    fams = [
        L.Familiar("mae", anotados["c1_mae"]),
        L.Familiar("pai", anotados["c1_pai"]),
        L.Familiar("avo_paterno", anotados["c1_pai"]),
    ]
    fontes = L.resolver_fontes(fams)
    assert [f.parentesco for f in fontes["paterna"].fontes] == ["pai"]
    assert [f.parentesco for f in fontes["paterna"].ignorados] == ["avo_paterno"]
    assert "Markov" in fontes["paterna"].motivo_ignorados


def test_avos_tem_prioridade_sobre_tios(anotados):
    fams = [
        L.Familiar("mae", anotados["c1_mae"]),
        L.Familiar("avo_paterno", anotados["c1_pai"]),
        L.Familiar("tio_paterno", anotados["c1_pai"]),
    ]
    fontes = L.resolver_fontes(fams)
    assert [f.parentesco for f in fontes["paterna"].fontes] == ["avo_paterno"]
    assert [f.parentesco for f in fontes["paterna"].ignorados] == ["tio_paterno"]


# ---------------------------------------------------------------------------
# Preservação do caminho clássico
# ---------------------------------------------------------------------------
def test_mae_e_pai_delegam_ao_vetor_dosagem_sem_mudar_nada(anotados, parametros, curada):
    fams = [L.Familiar("mae", anotados["c3_mae"], laudo_c9orf72=45), L.Familiar("pai", anotados["c3_pai"])]
    novo, _ = _vetor(fams, parametros, curada)
    antigo = genotipo.vetor_dosagem(
        anotados["c3_mae"], anotados["c3_pai"], parametros, laudo_c9orf72={"mae": 45}, tabela=curada
    )
    assert novo.tau_mae.isna().all() and novo.tau_pai.isna().all()  # τ implícito = dosagem/2
    for col in antigo.columns:
        assert list(novo[col].fillna("—")) == list(antigo[col].fillna("—")), col


def test_tau_implicito_nao_altera_o_locus_montado(anotados, parametros, curada):
    fams = [L.Familiar("mae", anotados["c1_mae"]), L.Familiar("pai", anotados["c1_pai"])]
    vetor, _ = _vetor(fams, parametros, curada)
    l = loci_de_vetor(vetor, parametros, sexo="F")[0]
    assert l.tau_mae_explicito is None and l.tau_pai_explicito is None
    assert not l.linhagem_reconstruida
    assert l.tau_mae == 0.0 and l.tau_pai == 0.5
    assert l.p_portador_exato == pytest.approx(0.5)


# ---------------------------------------------------------------------------
# Reconstrução por avós e tios
# ---------------------------------------------------------------------------
@pytest.mark.parametrize(
    "parentesco,esperado",
    [("pai", 0.50), ("avo_paterno", 0.25), ("avo_paterna", 0.25), ("tio_paterno", 0.25)],
)
def test_um_parente_heterozigoto_por_linhagem(anotados, parametros, curada, parentesco, esperado):
    fams = [L.Familiar("mae", anotados["c1_mae"]), L.Familiar(parentesco, anotados["c1_pai"])]
    vetor, _ = _vetor(fams, parametros, curada)
    assert vetor.p_portador_exato.iloc[0] == pytest.approx(esperado)


def test_avo_e_avo_heterozigotos_somam(anotados, parametros, curada):
    """τ = (d₁ + d₂)/4 = (1+1)/4 = 1/2: dois avós heterozigotos equivalem a um genitor heterozigoto."""
    fams = [
        L.Familiar("mae", anotados["c1_mae"]),
        L.Familiar("avo_paterno", anotados["c1_pai"]),
        L.Familiar("avo_paterna", anotados["c1_pai"]),
    ]
    vetor, _ = _vetor(fams, parametros, curada)
    assert vetor.tau_pai.iloc[0] == pytest.approx(0.5)
    assert vetor.p_portador_exato.iloc[0] == pytest.approx(0.5)


def test_linhagem_sem_arquivo_fica_com_tau_zero_e_avisa(anotados, parametros, curada):
    fams = [L.Familiar("mae", anotados["c3_mae"], laudo_c9orf72=45)]
    vetor, fontes = _vetor(fams, parametros, curada)
    assert not fontes["paterna"].tem_dados
    assert (vetor.tau_pai == 0).all()
    assert any("nenhum arquivo enviado" in a for a in L.avisos(fontes, fams))


def test_tio_nao_portador_nao_vira_evidencia(anotados, parametros, curada):
    """O tio sem a variante é lido e listado, mas não desloca o cálculo (τ = 0), e isso é dito ao usuário."""
    fams = [L.Familiar("mae", anotados["c1_pai"]), L.Familiar("tio_paterno", anotados["c1_mae"])]
    vetor, fontes = _vetor(fams, parametros, curada)
    assert vetor.tau_pai.iloc[0] == 0.0
    assert vetor.tau_mae.iloc[0] == pytest.approx(0.5)  # a "mãe" aqui é o VCF heterozigoto
    msgs = " ".join(L.avisos(fontes, fams))
    assert "não portador" in msgs and "frequência alélica" in msgs


def test_laudo_do_c9orf72_de_uma_avo(anotados, parametros, curada):
    fams = [
        L.Familiar("avo_materna", anotados["c3_mae"], laudo_c9orf72=45),
        L.Familiar("pai", anotados["c3_pai"]),
    ]
    vetor, _ = _vetor(fams, parametros, curada)
    por_gene = vetor.set_index("gene")
    assert por_gene.loc["C9orf72", "tau_mae"] == pytest.approx(0.25)
    assert por_gene.loc["C9orf72", "p_portador_exato"] == pytest.approx(0.25)
    assert por_gene.loc["SOD1", "p_portador_exato"] == pytest.approx(0.50)  # pai com VCF, inalterado


def test_heranca_recessiva_multiplica_as_duas_linhagens(anotados, parametros, curada):
    """Recessiva: P(portador) = τ_m · τ_f; com um avô de cada lado, (1/4)² = 1/16."""
    fams = [L.Familiar("avo_materna", anotados["c1_pai"]), L.Familiar("avo_paterno", anotados["c1_pai"])]
    vetor, _ = _vetor(fams, parametros, curada)
    vetor.loc[:, "heranca"] = "recessiva"
    tm, tf = vetor.tau_mae.iloc[0], vetor.tau_pai.iloc[0]
    assert (tm, tf) == (0.25, 0.25)
    assert prob_portador_tau(tm, tf, "recessiva") == pytest.approx(1 / 16)


# ---------------------------------------------------------------------------
# A marginalização bate com a simulação direta do pedigree
# ---------------------------------------------------------------------------
def test_marginalizacao_coincide_com_simulacao_de_duas_geracoes():
    """Simula avós -> genitor -> descendente e compara com o τ marginalizado usado pelo artefato."""
    rng = np.random.default_rng(20261124)
    n = 400_000
    for d_avo1, d_avo2 in [(1, 0), (1, 1), (2, 0), (2, 2), (0, 0)]:
        # geração dos avós -> genitor
        dose_genitor = (rng.random(n) < d_avo1 / 2).astype(int) + (rng.random(n) < d_avo2 / 2).astype(int)
        # genitor -> descendente
        alelo = rng.random(n) < dose_genitor / 2
        tau_simulado = alelo.mean()
        tau_formula = (d_avo1 + d_avo2) / 4
        ep = np.sqrt(max(tau_formula * (1 - tau_formula), 1e-12) / n)
        assert abs(tau_simulado - tau_formula) < 4 * ep + 1e-6, (d_avo1, d_avo2)


def test_monte_carlo_do_artefato_reproduz_o_tau_reconstruido(anotados, parametros, curada):
    fams = [L.Familiar("mae", anotados["c1_mae"]), L.Familiar("avo_paterno", anotados["c1_pai"])]
    vetor, _ = _vetor(fams, parametros, curada)
    loci = loci_de_vetor(vetor, parametros, sexo="F")
    res = simular_numpy(loci, n=200_000, seed=11)
    p = res.portador[:, 0].mean()
    ep = np.sqrt(p * (1 - p) / res.n)
    assert abs(p - 0.25) < 4 * ep
    # a verificação de aderência do artefato (qui-quadrado do genótipo) continua válida com τ reconstruído
    fg = res.frequencias_genotipo().iloc[0]
    assert fg.valor_p > 0.001


def test_pymc_e_numpy_concordam_com_tau_reconstruido(anotados, parametros, curada):
    from ela_preditivo.rede_bayesiana import simular_pymc

    fams = [L.Familiar("mae", anotados["c1_mae"]), L.Familiar("avo_paterno", anotados["c1_pai"])]
    loci = loci_de_vetor(_vetor(fams, parametros, curada)[0], parametros, sexo="F")
    a = simular_numpy(loci, n=40_000, seed=3).portador[:, 0].mean()
    b = simular_pymc(loci, n=40_000, seed=3).portador[:, 0].mean()
    assert abs(a - 0.25) < 0.01 and abs(b - 0.25) < 0.01


# ---------------------------------------------------------------------------
# Tabelas do relatório
# ---------------------------------------------------------------------------
def test_tabela_de_linhagens_mostra_a_conta(anotados, parametros, curada):
    fams = [L.Familiar("mae", anotados["c1_mae"]), L.Familiar("avo_paterno", anotados["c1_pai"])]
    vetor, fontes = _vetor(fams, parametros, curada)
    t = L.tabela_linhagens(fontes, vetor)
    paterna = t[t.linhagem == "paterna"].iloc[0]
    assert paterna.origem == "avô paterno"
    assert paterna.fator_de_geracao == 0.5
    assert paterna.tau_probabilidade_de_transmissao == pytest.approx(0.25)
    assert "τ = (1/2) × 0.5" in paterna.conta


def test_tabela_de_limitacoes_declara_o_que_nao_foi_feito():
    t = L.tabela_limitacoes()
    texto = " ".join(t.to_numpy().ravel().astype(str)).lower()
    assert "não usado como evidência" in texto
    assert "frequência alélica" in texto
    assert "elston-stewart" in texto
    assert "de novo" in texto
    assert "irmãos" in texto


# ---------------------------------------------------------------------------
# Integração com o pipeline
# ---------------------------------------------------------------------------
def test_pipeline_com_familiares_grava_as_tabelas_de_linhagem(tmp_path, dir_cenarios):
    from ela_preditivo import pipeline

    r = pipeline.executar(
        None,
        None,
        tmp_path / "fam",
        sexo="F",
        n=1_000,
        motor="numpy",
        base_clinvar=False,
        figuras=False,
        familiares=[
            {"parentesco": "mae", "vcf": dir_cenarios / "cenario_1_mae.vcf"},
            {"parentesco": "avo_paterno", "vcf": dir_cenarios / "cenario_1_pai.vcf"},
        ],
    )
    nomes = {t["nome"] for t in r["tabelas"]}
    assert {"tabela_14_linhagens", "tabela_15_limitacoes_linhagens"} <= nomes
    assert r["resumo"].p_portador_exato.iloc[0] == pytest.approx(0.25)
    texto = (tmp_path / "fam" / "relatorio.md").read_text(encoding="utf-8")
    assert "## Linhagens materna e paterna" in texto
    assert "avô paterno" in texto
    import json

    meta = json.loads((tmp_path / "fam" / "metadados.json").read_text(encoding="utf-8"))
    assert meta["linhagens"]["paterna"] == "avô paterno"
    assert [f["parentesco"] for f in meta["familiares"]] == ["mae", "avo_paterno"]


def test_pipeline_sem_familiares_nao_ganha_tabelas_de_linhagem(tmp_path, dir_cenarios):
    from ela_preditivo import pipeline

    r = pipeline.executar(
        dir_cenarios / "cenario_1_mae.vcf",
        dir_cenarios / "cenario_1_pai.vcf",
        tmp_path / "classico",
        sexo="F",
        n=1_000,
        motor="numpy",
        base_clinvar=False,
        figuras=False,
    )
    nomes = {t["nome"] for t in r["tabelas"]}
    assert not any("linhagem" in n for n in nomes)
    assert r["fontes_linhagem"] is None
    assert r["resumo"].p_portador_exato.iloc[0] == pytest.approx(0.5)


# ---------------------------------------------------------------------------
# Laudo do C9orf72 em linhagem reconstruída
# ---------------------------------------------------------------------------
def test_laudo_de_avo_e_avo_nao_depende_da_ordem_dos_arquivos(anotados, parametros, curada):
    """Avó com laudo normal e avô com laudo expandido: τ = (0 + 1)/4, venha o arquivo de quem vier primeiro."""
    avo_normal = L.Familiar("avo_materna", anotados["c1_mae"], laudo_c9orf72=2)
    avo_expandido = L.Familiar("avo_materno", anotados["c1_mae"], laudo_c9orf72=45)
    pai = L.Familiar("pai", anotados["c1_mae"])
    for familiares in ([avo_normal, avo_expandido, pai], [avo_expandido, avo_normal, pai]):
        v, _ = _vetor(familiares, parametros, curada)
        expansao = v[v.tipo == "repeticao"]
        assert len(expansao) == 1
        assert expansao.tau_mae.item() == pytest.approx(0.25) and expansao.tau_pai.item() == 0.0
        assert expansao.p_portador_exato.item() == pytest.approx(0.25)


def test_laudo_de_parente_fora_do_calculo_e_avisado(anotados, parametros, curada):
    """Mãe com VCF e sem laudo, avó com laudo: a regra de prioridade deixa a avó de fora, e o VCF da mãe não diz nada
    sobre a expansão. O C9orf72 dessa linhagem não é avaliado, e o aviso diz isso com todas as letras."""
    familiares = [
        L.Familiar("mae", anotados["c1_mae"]),
        L.Familiar("avo_materna", anotados["c1_mae"], laudo_c9orf72=45),
        L.Familiar("pai", anotados["c1_mae"]),
    ]
    v, fontes = _vetor(familiares, parametros, curada)
    assert v.empty  # a regra de prioridade não mudou: nenhum lócus vem do laudo da avó
    msgs = L.avisos(fontes, familiares)
    aviso = [m for m in msgs if "não foi usado" in m]
    assert len(aviso) == 1 and "avó materna" in aviso[0] and "não foi avaliado" in aviso[0]
    assert "informe o laudo de repetições de mãe" in aviso[0]
    # com o laudo da própria mãe não há o que avisar
    familiares[0] = L.Familiar("mae", anotados["c1_mae"], laudo_c9orf72=45)
    v, fontes = _vetor(familiares, parametros, curada)
    assert len(v) == 1 and not any("não foi usado" in m for m in L.avisos(fontes, familiares))


def test_relatorio_da_linhagem_reconstruida_fala_do_parente_e_de_tau(tmp_path, dir_cenarios):
    """Avó materna com laudo de 45 repetições + pai: o número já era 25 %; o relatório passa a dizer de quem são os
    alelos e por onde vem a transmissão, sem a tabela alelo a alelo do casal, que supõe o genótipo do genitor."""
    import json

    import pandas as pd

    from ela_preditivo import pipeline

    r = pipeline.executar(
        None,
        None,
        tmp_path / "avo",
        sexo="F",
        n=1_000,
        motor="numpy",
        base_clinvar=False,
        figuras=False,
        familiares=[
            {"parentesco": "avo_materna", "vcf": dir_cenarios / "cenario_2_mae.vcf", "laudo_c9orf72": 45},
            {"parentesco": "pai", "vcf": dir_cenarios / "cenario_2_pai.vcf"},
        ],
    )
    assert r["resumo"].p_portador_exato.iloc[0] == pytest.approx(0.25)
    nomes = {t["nome"] for t in r["tabelas"]}
    assert "tabela_11_alelos_c9orf72" in nomes and "tabela_13_limitacoes_c9orf72" in nomes
    assert "tabela_12_transmissao_c9orf72" not in nomes
    t11 = pd.read_csv(tmp_path / "avo" / "tabelas" / "tabela_11_alelos_c9orf72.csv")
    assert set(t11.parente) == {"avó materna"} and t11.repeticoes.max() == 45 and bool(t11.conta_como_risco.any())
    texto = (tmp_path / "avo" / "relatorio.md").read_text(encoding="utf-8")
    assert "τ = 0.25 pela linhagem materna (avó materna) e 0 pela paterna (pai)" in texto
    assert "dosagens mãe/pai" not in texto and "- Mãe:" not in texto
    assert "- Linhagem materna (avó materna):" in texto and "- Linhagem paterna (pai):" in texto
    assert "laudo do C9orf72: avó materna: 45 repetições" in texto
    assert "Alelos do laudo — avó materna: 45 repetições" in texto
    meta = json.loads((tmp_path / "avo" / "metadados.json").read_text(encoding="utf-8"))
    assert meta["laudo_c9orf72"] == {"avo_materna": 45}
    # linhagem sem nenhum arquivo: o relatório diz isso, em vez de repetir a qualidade de outro arquivo
    r = pipeline.executar(
        None,
        None,
        tmp_path / "so_pai",
        n=500,
        motor="numpy",
        base_clinvar=False,
        figuras=False,
        familiares=[{"parentesco": "pai", "vcf": dir_cenarios / "cenario_1_pai.vcf"}],
    )
    texto = (tmp_path / "so_pai" / "relatorio.md").read_text(encoding="utf-8")
    assert "- Linhagem materna (sem informação): nenhum arquivo enviado." in texto
