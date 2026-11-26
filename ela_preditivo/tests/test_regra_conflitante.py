"""Regra qualificada para classificação conflitante (TCC 4.2.2, ajuste em redação).

Por padrão uma variante "Conflicting classifications of pathogenicity" não sustenta risco. A regra abre uma
exceção estreita, com dois critérios declarados no YAML (`regra_conflitante`), e estes testes fixam tanto o
comportamento quanto a estreiteza da exceção: na base real do ClinVar ela aceita uma única variante.
"""

from __future__ import annotations

import numpy as np
import pandas as pd
import pytest

from ela_preditivo import anotacao

CONFLITO_D91A = "Pathogenic (5)|Likely pathogenic (9)|Uncertain significance (5)|Likely benign (1)"
FENOTIPO_D91A = "Amyotrophic lateral sclerosis type 1|Amyotrophic lateral sclerosis 1, autosomal recessive|not provided"


def test_proporcao_patogenica_le_os_dois_formatos_de_abertura():
    f = anotacao.proporcao_patogenica
    assert f(CONFLITO_D91A) == pytest.approx(14 / 20)
    # formato do CLNSIGCONF do VCF, com sublinhado no lugar do espaço
    assert f("Pathogenic(5)|Likely_pathogenic(9)|Uncertain_significance(5)|Likely_benign(1)") == pytest.approx(0.7)
    assert f("Uncertain significance (3)|Benign (1)") == pytest.approx(0.0)
    assert np.isnan(f(None)) and np.isnan(f("")) and np.isnan(f("sem contagens"))


def test_heranca_declarada_so_conta_fenotipo_de_ela():
    h = anotacao.heranca_declarada
    assert h(FENOTIPO_D91A) == "recessiva"
    assert h("Amyotrophic lateral sclerosis 6, autosomal dominant") == "dominante"
    assert (
        h("Amyotrophic lateral sclerosis, autosomal dominant|Amyotrophic lateral sclerosis 1, autosomal recessive")
        == "ambas"
    )
    # herança declarada num fenótipo que não é ELA não vale
    assert h("Frontotemporal dementia, autosomal dominant") is None
    assert h("Amyotrophic lateral sclerosis") is None
    assert h(None) is None


def test_bloco_do_yaml_esta_declarado_e_provisorio():
    regra = anotacao.regra_conflitante_padrao()
    assert regra["maioria_minima"] == 0.5
    assert regra["estrita"] is True
    assert regra["exigir_heranca_declarada"] is True
    # o critério é escolha metodológica, não valor de literatura: fica marcado como provisório
    assert regra["confirmar"] is True
    assert "4.2.2" in regra["citacao"]


def _linha(conflito, fenotipos, heranca=None):
    return pd.DataFrame(
        [
            {
                "gene": "SOD1",
                "cromossomo": "21",
                "posicao_grch38": 31667290,
                "ref": "A",
                "alt": "C",
                "rs": "rs80265967",
                "clnsig": "Conflicting classifications of pathogenicity",
                "estrelas": 1,
                "conflito": conflito,
                "fenotipos": fenotipos,
                "heranca": heranca,
                "tipo": "snv",
            }
        ]
    )


def test_as_duas_condicoes_sao_necessarias():
    # (a) maioria patogênica, mas sem herança declarada em fenótipo de ELA → continua conflitante
    t = anotacao._completar_colunas(_linha(CONFLITO_D91A, "not provided"), "teste")
    assert t.iloc[0].classe == "conflitante" and not t.iloc[0].regra_qualificada
    assert t.iloc[0].proporcao_patogenica == pytest.approx(0.7)

    # (b) herança declarada, mas sem maioria patogênica → continua conflitante
    t = anotacao._completar_colunas(_linha("Pathogenic (2)|Uncertain significance (9)", FENOTIPO_D91A), "teste")
    assert t.iloc[0].classe == "conflitante" and not t.iloc[0].regra_qualificada

    # as duas → risco, com a herança do PhenotypeList e o rastro na nota
    t = anotacao._completar_colunas(_linha(CONFLITO_D91A, FENOTIPO_D91A), "teste")
    linha = t.iloc[0]
    assert linha.classe == "risco" and bool(linha.regra_qualificada)
    assert linha.heranca == "recessiva" and linha.heranca_declarada == "recessiva"
    assert CONFLITO_D91A in linha.nota_regra and "70 %" in linha.nota_regra


def test_bloco_vazio_desliga_a_regra():
    t = anotacao._completar_colunas(_linha(CONFLITO_D91A, FENOTIPO_D91A), "teste", regra={})
    assert t.iloc[0].classe == "conflitante" and not t.iloc[0].regra_qualificada


def test_criterios_sao_configuraveis():
    meio = "Pathogenic (5)|Likely pathogenic (5)|Uncertain significance (10)"  # exatamente 50 %
    estrita = {"maioria_minima": 0.5, "estrita": True, "exigir_heranca_declarada": True}
    assert anotacao._completar_colunas(_linha(meio, FENOTIPO_D91A), "t", estrita).iloc[0].classe == "conflitante"
    nao_estrita = {**estrita, "estrita": False}
    assert anotacao._completar_colunas(_linha(meio, FENOTIPO_D91A), "t", nao_estrita).iloc[0].classe == "risco"
    sem_heranca = {**estrita, "exigir_heranca_declarada": False}
    t = anotacao._completar_colunas(_linha(CONFLITO_D91A, "not provided"), "t", sem_heranca)
    assert t.iloc[0].classe == "risco"


def test_os_dois_modos_declarados_ficam_pendentes_ate_a_tabela_curada():
    ambos = "Amyotrophic lateral sclerosis, autosomal dominant|Amyotrophic lateral sclerosis 1, autosomal recessive"
    t = anotacao._completar_colunas(_linha(CONFLITO_D91A, ambos), "teste")
    linha = t.iloc[0]
    # não decide sozinho qual modo vale: fica conflitante e marcado como pendente
    assert linha.classe == "conflitante" and not linha.regra_qualificada
    assert str(linha.nota_regra).startswith(anotacao.MARCA_PENDENTE)


def test_config_alternativo_controla_a_regra_no_pipeline(tmp_path, dir_cenarios):
    """A regra vem do mesmo YAML dos demais parâmetros: com `config` apontando para um arquivo em que ela está desligada
    (ou mais exigente), a conflitante deixa de sustentar risco e o relatório declara o critério que valeu."""
    import yaml

    from ela_preditivo import pipeline
    from ela_preditivo.calibracao import CAMINHO_PADRAO

    base = tmp_path / "base.csv"  # só a SOD1 p.Asp91Ala, conflitante, com a abertura e o fenótipo do ClinVar
    pd.DataFrame(
        [
            {
                "#AlleleID": "17",
                "Name": "NM_000454.5(SOD1):c.272A>C (p.Asp91Ala)",
                "GeneSymbol": "SOD1",
                "ClinicalSignificance": "Conflicting classifications of pathogenicity",
                "RS# (dbSNP)": "80265967",
                "PhenotypeList": FENOTIPO_D91A,
                "Assembly": "GRCh38",
                "Chromosome": "21",
                "ReviewStatus": "criteria provided, conflicting classifications",
                "NumberSubmitters": "20",
                "VariationID": "13894",
                "PositionVCF": "31667290",
                "ReferenceAlleleVCF": "A",
                "AlternateAlleleVCF": "C",
                "ClassificacaoConflitante": CONFLITO_D91A,
            }
        ]
    ).to_csv(base, index=False)
    padrao = yaml.safe_load(CAMINHO_PADRAO.read_text(encoding="utf-8"))

    def executar(nome, regra=None):
        config = None
        if regra is not None:
            config = tmp_path / f"{nome}.yaml"
            config.write_text(
                yaml.safe_dump({**padrao, "regra_conflitante": regra}, allow_unicode=True), encoding="utf-8"
            )
        r = pipeline.executar(
            dir_cenarios / "cenario_4_mae.vcf",
            dir_cenarios / "cenario_4_pai.vcf",
            tmp_path / nome,
            n=300,
            motor="numpy",
            figuras=False,
            base_clinvar=base,
            config=config,
        )
        return r, (tmp_path / nome / "relatorio.md").read_text(encoding="utf-8")

    r, texto = executar("padrao")
    assert r["res"] is not None and r["resumo"].p_portador_exato.iloc[0] == pytest.approx(0.25)
    assert "pela regra qualificada: mais da metade das classificações" in texto
    r, texto = executar("desligada", {})
    assert r["res"] is None and "pela regra qualificada" not in texto
    r, texto = executar("exigente", {"maioria_minima": 0.8, "estrita": True, "exigir_heranca_declarada": True})
    assert r["res"] is None  # 70 % não passa de 80 %
    assert "pela regra qualificada: mais de 80% das classificações" in texto
