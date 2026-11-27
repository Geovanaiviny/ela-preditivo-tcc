"""Duas regras lidas do PhenotypeList do próprio registro do ClinVar e aplicadas às variantes patogênicas.

- Condição fora do espectro da ELA: a variante é patogênica para outra doença e não conta como risco de ELA.
- Herança recessiva declarada num fenótipo de ELA: usada no lugar do padrão do gene, que é dominante.

Na base real do ClinVar a primeira alcança cinco variantes e a segunda, duas; os cinco cenários não mudam.
"""

from __future__ import annotations

import warnings

import pandas as pd
import pytest

from ela_preditivo import anotacao, pipeline

TREMOR = "Tremor, hereditary essential, 4"
TETRAPLEGIA = "Spastic tetraplegia and axial hypotonia, progressive"
ELA6_RECESSIVA = "Amyotrophic lateral sclerosis 6, autosomal recessive"
# FUS p.His517Gln e FUS p.Gln290Ter, nas coordenadas da base real (GRCh38)
H517Q = ("16", 31191408, "rs121909667", "C", "G")
Q290X = ("16", 31189158, "rs387907274", "C", "T")


@pytest.mark.parametrize(
    "fenotipos, esperado",
    [
        (TREMOR, [TREMOR]),
        (f"not provided|{TETRAPLEGIA}", [TETRAPLEGIA]),
        ("Nanophthalmos_4", ["Nanophthalmos 4"]),  # CLNDN do VCF, com sublinhado
        (f"{TREMOR};Nanophthalmos 4", [TREMOR, "Nanophthalmos 4"]),
        # alguma condição do espectro da ELA no registro → nada a excluir
        (f"Amyotrophic lateral sclerosis type 6|{TREMOR}", []),
        ("FRONTOTEMPORAL DEMENTIA WITH TDP43 INCLUSIONS, TARDBP-RELATED", []),
        ("Motor neuron disease", []),
        ("ALS1", []),
        ("FTDALS1", []),
        # só rótulos genéricos: não há condição nomeada
        ("not provided", []),
        ("not specified|SOD1-related disorder|See cases|Inborn genetic diseases", []),
        (None, []),
        ("", []),
    ],
)
def test_condicoes_fora_do_espectro(fenotipos, esperado):
    assert anotacao.condicoes_fora_do_espectro(fenotipos) == esperado


def _linha(fenotipos, clnsig="Pathogenic", heranca=None):
    return pd.DataFrame(
        [
            {
                "gene": "FUS",
                "cromossomo": "16",
                "posicao_grch38": 31191408,
                "ref": "C",
                "alt": "G",
                "rs": "rs121909667",
                "nome_curto": "p.His517Gln",
                "clnsig": clnsig,
                "estrelas": 1,
                "fenotipos": fenotipos,
                "heranca": heranca,
                "tipo": "snv",
            }
        ]
    )


def test_patogenica_para_outra_condicao_nao_e_risco():
    linha = anotacao._completar_colunas(_linha(TREMOR), "teste").iloc[0]
    assert linha.classe == anotacao.CLASSE_OUTRA_CONDICAO
    assert linha.nota_regra.startswith(anotacao.MARCA_OUTRA_CONDICAO) and TREMOR in linha.nota_regra
    # a classificação do ClinVar não é alterada: muda a classe usada pelo artefato
    assert linha.clnsig == "Pathogenic"


@pytest.mark.parametrize("fenotipos", ["not provided", "FUS-related disorder", f"ALS6|{TREMOR}", None])
def test_sem_condicao_nomeada_fora_do_espectro_continua_risco(fenotipos):
    linha = anotacao._completar_colunas(_linha(fenotipos), "teste").iloc[0]
    assert linha.classe == "risco" and linha.nota_regra is None


def test_a_regra_da_condicao_so_alcanca_a_classe_de_risco():
    linha = anotacao._completar_colunas(_linha(TREMOR, clnsig="Uncertain significance"), "teste").iloc[0]
    assert linha.classe == "vus" and linha.nota_regra is None


def test_heranca_recessiva_declarada_substitui_o_padrao_do_gene():
    linha = anotacao._completar_colunas(_linha(ELA6_RECESSIVA), "teste").iloc[0]
    assert linha.classe == "risco" and linha.heranca == "recessiva"
    assert linha.nota_regra.startswith(anotacao.MARCA_HERANCA)
    assert not linha.regra_qualificada  # não é a regra das conflitantes


@pytest.mark.parametrize(
    "fenotipos",
    [
        "Amyotrophic lateral sclerosis type 6",  # nenhum modo declarado
        "Amyotrophic lateral sclerosis 6, autosomal dominant",
        f"Amyotrophic lateral sclerosis 6, autosomal dominant|{ELA6_RECESSIVA}",  # os dois modos
        "Frontotemporal dementia, autosomal recessive",  # modo declarado fora de um fenótipo de ELA
    ],
)
def test_sem_recessiva_unica_declarada_a_heranca_fica_para_o_padrao_do_gene(fenotipos):
    linha = anotacao._completar_colunas(_linha(fenotipos), "teste").iloc[0]
    assert linha.classe == "risco" and not isinstance(linha.heranca, str) and linha.nota_regra is None


def test_heranca_ja_informada_na_tabela_nao_e_trocada():
    linha = anotacao._completar_colunas(_linha(ELA6_RECESSIVA, heranca="dominante"), "teste").iloc[0]
    assert linha.heranca == "dominante" and linha.nota_regra is None


def _base(tmp_path, linha_vs, variant_summary_fake, fenotipos_por_variante):
    linhas = []
    for i, ((crom, pos, rs, ref, alt), nome, fenotipos) in enumerate(fenotipos_por_variante, start=1):
        l = linha_vs(
            i, "FUS", nome, "Pathogenic", "criteria provided, single submitter", rs[2:], crom, pos, ref, alt, 100 + i
        )
        l[13] = fenotipos  # PhenotypeList
        linhas.append(l)
    return variant_summary_fake(tmp_path / "clinvar_20260928.txt", linhas)


def test_heranca_da_tabela_curada_prevalece_sobre_a_declarada(tmp_path, linha_vs, variant_summary_fake):
    base = _base(
        tmp_path, linha_vs, variant_summary_fake, [(H517Q, "NM_004960.4(FUS):c.1551C>G (p.His517Gln)", ELA6_RECESSIVA)]
    )
    curada = anotacao._completar_colunas(
        _linha(None, heranca="dominante").assign(citacao="conferida à mão"), "tabela_curada"
    )
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        linha = anotacao.tabela_anotacao(base_real=base, curada=curada).iloc[0]
    assert linha.heranca == "dominante" and linha.heranca_declarada == "recessiva"
    assert not isinstance(linha.nota_regra, str)


def _executar(tmp_path, vcf_minimo, base, variante, gt_mae, gt_pai, nome):
    mae = vcf_minimo(tmp_path / f"{nome}_mae.vcf", "MAE", [(*variante, gt_mae)])
    pai = vcf_minimo(tmp_path / f"{nome}_pai.vcf", "PAI", [(*variante, gt_pai)])
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        return pipeline.executar(
            mae,
            pai,
            tmp_path / nome,
            sexo="F",
            idade_atual=30,
            n=600,
            seed=3,
            motor="numpy",
            figuras=False,
            base_clinvar=base,
        )


@pytest.mark.parametrize("gt_pai, transmissao", [("0/0", 0.0), ("0/1", 0.25)])
def test_pipeline_calcula_a_transmissao_pela_heranca_declarada(
    tmp_path, linha_vs, variant_summary_fake, vcf_minimo, gt_pai, transmissao
):
    base = _base(
        tmp_path, linha_vs, variant_summary_fake, [(H517Q, "NM_004960.4(FUS):c.1551C>G (p.His517Gln)", ELA6_RECESSIVA)]
    )
    r = _executar(tmp_path, vcf_minimo, base, H517Q, "0/1", gt_pai, "recessiva")
    locus = r["vetor"].iloc[0]
    assert locus.heranca == "recessiva" and locus.p_portador_exato == pytest.approx(transmissao)
    assert locus.observacao.startswith(anotacao.MARCA_HERANCA)
    relatorio = (tmp_path / "recessiva" / "relatorio.md").read_text(encoding="utf-8")
    assert "Herança recessiva usada no lugar do padrão do gene" in relatorio and "FUS p.His517Gln" in relatorio


def test_pipeline_nao_conta_a_variante_de_outra_condicao_e_avisa(tmp_path, linha_vs, variant_summary_fake, vcf_minimo):
    base = _base(tmp_path, linha_vs, variant_summary_fake, [(Q290X, "NM_004960.4(FUS):c.868C>T (p.Gln290Ter)", TREMOR)])
    r = _executar(tmp_path, vcf_minimo, base, Q290X, "0/1", "0/0", "outra")
    assert r["res"] is None and r["vetor"].empty
    relatorio = (tmp_path / "outra" / "relatorio.md").read_text(encoding="utf-8")
    assert "patogênicas no ClinVar para outra condição" in relatorio
    assert "FUS p.Gln290Ter" in relatorio and TREMOR in relatorio
    # com genótipo 0/0 nos dois genitores a variante não está presente e o aviso do resultado não aparece
    r = _executar(tmp_path, vcf_minimo, base, Q290X, "0/0", "0/0", "ausente")
    relatorio = (tmp_path / "ausente" / "relatorio.md").read_text(encoding="utf-8")
    assert "patogênicas no ClinVar para outra condição" not in relatorio


def test_alcance_das_duas_regras_na_base_real(base_real):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        t = anotacao.tabela_anotacao(base_real)
    outra = t[t.classe == anotacao.CLASSE_OUTRA_CONDICAO]
    assert sorted(outra.gene + " " + outra.nome_curto) == [
        "FUS p.Arg495fs",
        "FUS p.Gln290Ter",
        "SOD1 c.357_357+2del",
        "SOD1 p.Cys112fs",
        "SOD1 p.Gly73Asp",
    ]
    assert outra.clnsig.str.contains("athogenic").all()  # seguem patogênicas no ClinVar
    risco = t[t.classe == "risco"]
    assert len(risco) == 213
    # recessivas: a p.Asp91Ala (tabela curada e regra das conflitantes) e as duas com herança declarada no registro
    recessivas = risco[risco.heranca == "recessiva"]
    assert sorted(recessivas.gene + " " + recessivas.nome_curto) == [
        "FUS p.His517Gln",
        "SOD1 p.Asp91Ala",
        "SOD1 p.Ile105Phe",
    ]
    pela_declarada = recessivas[recessivas.nota_regra.fillna("").str.startswith(anotacao.MARCA_HERANCA)]
    assert sorted(pela_declarada.nome_curto) == ["p.His517Gln", "p.Ile105Phe"]
