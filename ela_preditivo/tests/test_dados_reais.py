"""Testes com o subconjunto real do ClinVar dos quatro genes (TCC 4.2.2). Rodam só quando os arquivos estão na máquina
(`ELA_DADOS_BRUTOS` ou `dados_reais/` na raiz do repositório); caso contrário são pulados (fixture `base_real`)."""

import warnings

import pandas as pd
import pytest

from ela_preditivo import anotacao, cenarios, genotipo, ingestao, pipeline


@pytest.fixture(scope="module")
def base(base_real):
    return anotacao.carregar_base_real(base_real)


def test_base_real_carrega_os_quatro_genes(base, base_real):
    assert set(base.gene) == {"SOD1", "C9orf72", "TARDBP", "FUS"} and len(base) > 1000
    assert (base.classe == "conflitante").sum() > 0 and base.attrs["base"][
        "sha256"
    ]  # conflitantes contadas à parte; versão identificada
    assert base.fonte.iloc[0] in {"clinvar_base_consolidada", "clinvar_variant_summary", "clinvar_vcf"}
    assert not base.duplicated(["cromossomo", "posicao_grch38", "ref", "alt"]).any()
    assert base.classe.isin(anotacao.CLASSES).all() and (base.classe == "risco").sum() > 100
    assert base.estrelas.between(0, 4).all()
    # o VCF do ClinVar, quando está ao lado, lê o mesmo recorte
    vcf = base_real.with_name("clinvar_ela_4genes.vcf")
    if vcf.exists():
        v = anotacao.carregar_clinvar_vcf(vcf)
        assert set(v.gene) == set(base.gene) and abs(len(v) - len(base)) < 150


def test_variantes_curadas_batem_com_o_clinvar(base):
    b = base.set_index(["cromossomo", "posicao_grch38", "ref", "alt"])
    a5v = b.loc[("21", 31659783, "C", "T")]
    assert a5v.classe == "risco" and a5v.estrelas == 2 and a5v.rs == "rs121912442" and a5v.nome_curto == "p.Ala5Val"
    assert b.loc[("1", 11022418, "A", "G")].classe == "risco"  # TARDBP p.Met337Val
    assert b.loc[("16", 31191418, "C", "T")].classe == "risco"  # FUS p.Arg521Cys
    assert b.loc[("21", 31659509, "G", "T")].classe == "benigna"  # rs17883296 (exemplo do TCC)
    # SOD1 p.Asp91Ala: conflitante no ClinVar, promovida a risco pela regra qualificada (TCC 4.2.2). O dado de
    # origem não muda — o que muda é a classe final, e o motivo fica registrado em `nota_regra`.
    d91a = b.loc[("21", 31667290, "A", "C")]
    assert "Conflicting" in str(d91a.clnsig)
    assert d91a.classe == "risco" and bool(d91a.regra_qualificada)
    # um rs, três alelos no FUS: a chave de coordenadas distingue
    assert len(base[base.rs == "rs121909668"]) >= 2


def test_tabela_mesclada_e_regra_qualificada_d91a(base_real):
    """Antes da regra qualificada a D91A divergia entre as fontes (curada: Pathogenic; ClinVar: conflitante) e a
    mescla emitia aviso. Com a regra, a classe final do ClinVar passa a ser `risco` e as duas fontes concordam:
    não há mais divergência a reportar. A herança continua vindo da tabela curada."""
    with warnings.catch_warnings():
        warnings.simplefilter("error")  # nenhum aviso de divergência deve ser emitido
        t = anotacao.tabela_anotacao(base_real=base_real)
    assert t.attrs["fontes"]["n_curada_extra"] == 1  # só a expansão do C9orf72 vem da curada
    d = t[(t.posicao_grch38 == 31667290) & (t.alt == "C")].iloc[0]
    assert d.classe == "risco" and bool(d.regra_qualificada) and d.heranca == "recessiva"
    assert d.clnsig_curada is None and d.divergencia_curada is None
    assert t[t.posicao_grch38 == 31659783].iloc[0].heranca == "dominante"


def test_cenarios_sinteticos_contra_base_real(dir_cenarios, parametros, base_real):
    t = anotacao.tabela_anotacao(base_real=base_real)
    esperado_fonte = t.attrs["fontes"]["base_real"]
    for c in cenarios.CENARIOS:
        mae = anotacao.anotar(ingestao.ler_vcf(dir_cenarios / f"cenario_{c.numero}_mae.vcf"), t)
        pai = anotacao.anotar(ingestao.ler_vcf(dir_cenarios / f"cenario_{c.numero}_pai.vcf"), t)
        v = genotipo.vetor_dosagem(mae, pai, parametros, laudo_c9orf72=c.laudo_c9orf72, tabela=t)
        e = c.esperado
        if c.numero == 4:
            # D91A: conflitante no ClinVar, aceita pela regra qualificada (TCC 4.2.2) → lócus recessivo
            assert (mae[mae.posicao == 31667290].classe == "risco").all()
            assert (mae[mae.posicao == 31667290].regra_qualificada).all()
            assert set(v.gene) == {"SOD1"} and v.iloc[0].heranca == "recessiva"
            assert int(v.iloc[0].dosagem_mae) == 1 and int(v.iloc[0].dosagem_pai) == 1
            continue
        assert set(v.gene) == set(e.gene)
        assert (
            mae.loc[mae.anotada.fillna(False) & (mae.tipo != "repeticao"), "fonte_anotacao"].str.startswith(
                esperado_fonte
            )
        ).all()
        ind = anotacao.indicadores_qualidade(mae)
        assert ind["montagem_coerente"] is True and ind["risco_com_frequencia_acima_1pct"] == 0


def test_pipeline_cenario_3_com_base_real(dir_cenarios, tmp_path, base_real):
    r = pipeline.executar(
        dir_cenarios / "cenario_3_mae.vcf",
        dir_cenarios / "cenario_3_pai.vcf",
        tmp_path / "c3r",
        sexo="M",
        n=800,
        motor="numpy",
        figuras=False,
        laudo_c9orf72={"mae": 45},
        base_clinvar=base_real,
    )
    assert len(r["loci"]) == 2
    texto = (tmp_path / "c3r" / "relatorio.md").read_text(encoding="utf-8")
    assert "clinvar_" in texto and "p.Ala5Val" in texto
    r4 = pipeline.executar(
        dir_cenarios / "cenario_4_mae.vcf",
        dir_cenarios / "cenario_4_pai.vcf",
        tmp_path / "c4r",
        n=300,
        motor="numpy",
        figuras=False,
        base_clinvar=base_real,
    )
    texto4 = (tmp_path / "c4r" / "relatorio.md").read_text(encoding="utf-8")
    assert r4["res"] is not None and len(r4["loci"]) == 1
    # o relatório mantém o dado de origem à vista e explica por que a variante entrou
    assert "Conflicting" in texto4 and "regra qualificada para classificação conflitante" in texto4


def test_impacto_da_regra_qualificada_na_base_real(base):
    """A exceção é estreita: entre as conflitantes da base real, uma única variante é aceita.

    É o número que sustenta a regra numa banca — ela não foi escrita para deixar passar o cenário 4, e sim com
    critérios que, aplicados à base inteira, aceitam exatamente um caso.
    """
    conflitantes = base[base.clnsig.astype(str).str.contains("Conflicting", na=False)]
    assert len(conflitantes) == 73
    aceitas = base[base.regra_qualificada.astype(bool)]
    assert len(aceitas) == 1
    d = aceitas.iloc[0]
    assert d.gene == "SOD1" and d.rs == "rs80265967"
    assert d.classe == "risco" and d.heranca_declarada == "recessiva"
    assert d.proporcao_patogenica == pytest.approx(14 / 20)
    # continua sendo conflitante no ClinVar: a regra muda a classe, não o dado de origem
    assert "Conflicting" in str(d.clnsig)


def test_cenario_4_recessivo_entra_com_a_base_real(base_real, dir_cenarios, tmp_path):
    """Com a regra, o cenário 4 (ambos heterozigotos SOD1 p.Asp91Ala) volta a produzir resultado pela base real."""
    r = pipeline.executar(
        dir_cenarios / "cenario_4_mae.vcf",
        dir_cenarios / "cenario_4_pai.vcf",
        saida=tmp_path / "c4",
        sexo="F",
        n=400,
        motor="numpy",
        figuras=False,
    )
    loci = r["loci"]
    assert len(loci) == 1
    l = loci[0]
    assert l.gene == "SOD1" and l.heranca == "recessiva"
    assert l.p_portador_exato == pytest.approx(0.25)  # (1/2)(1/2): só o homozigoto está em risco
    rel = (tmp_path / "c4" / "relatorio.md").read_text(encoding="utf-8")
    assert "regra qualificada para classificação conflitante" in rel
    assert "Aproximação de penetrância" in rel  # Douglas & Baralle excluíram a p.Asp91Ala da estimativa
