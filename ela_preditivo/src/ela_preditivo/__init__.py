"""ela_preditivo — protótipo de apoio ao aconselhamento genético preditivo da ELA.

Camadas (TCC, seções 4.3 a 4.6): ingestão e anotação de VCFs parentais; núcleo estocástico
(Rede Bayesiana + Monte Carlo); análise de sobrevivência; relatório.
"""

from __future__ import annotations

import os
from pathlib import Path

__version__ = "0.1.0"

GENES = ("SOD1", "C9orf72", "TARDBP", "FUS")

# Raiz do projeto (diretório que contém config/ e data/). Pode ser sobrescrita por ELA_PREDITIVO_RAIZ.
RAIZ_PROJETO = Path(os.environ.get("ELA_PREDITIVO_RAIZ", Path(__file__).resolve().parents[2]))
DIR_CONFIG = RAIZ_PROJETO / "config"
DIR_DADOS = RAIZ_PROJETO / "data"
# Dados reais (subconjunto do ClinVar/dbSNP dos quatro genes, TCC 4.2.2): fora do pacote e fora do versionamento.
# Caminho em ELA_DADOS_BRUTOS; padrão: pasta `dados_reais/` na raiz do repositório (ignorada pelo git).
DIR_DADOS_BRUTOS = Path(os.environ.get("ELA_DADOS_BRUTOS", RAIZ_PROJETO.parent / "dados_reais"))

# Delimitação do que o artefato personaliza e do que ele NÃO personaliza. Texto único, usado pelo relatório de
# cada execução e pela interface, para que as duas apresentações digam exatamente a mesma coisa.
DELIMITACAO_PERSONALIZACAO = (
    "A personalização vem exclusivamente dos dados individuais informados: as variantes de risco identificadas "
    "nos VCFs dos dois genitores, o laudo de repetições do C9orf72 e os dados cadastrais do descendente (sexo e "
    "idade atual). Nada além disso entra no cálculo.",
    "Genótipo dos pais não é histórico familiar. O artefato usa o genótipo dos dois genitores, que é informação "
    "genética da família, mas NÃO usa histórico familiar de doença — quem adoeceu, com que idade, em quantas "
    "gerações. Esses dados não são coletados nem participam de nenhum cálculo.",
    "Ancestralidade NÃO é avaliada. O artefato não infere nem utiliza ancestralidade genética. As penetrâncias e "
    "as curvas de idade de início vêm de coortes europeias e norte-americanas e são aplicadas igualmente a "
    "qualquer pessoa, sem ajuste populacional; não há coortes brasileiras entre as fontes.",
    "Os lóci são combinados sob hipótese de independência entre genes, 1 − ∏(1 − P_g). Oligogenia, epistasia, "
    "fatores modificadores, mosaicismo, variantes de novo e faseamento não são modelados.",
    "A coorte da camada de sobrevivência é sintética, gerada pelo próprio Monte Carlo a partir dos parâmetros da "
    "literatura; não são dados clínicos observados.",
    "Em resumo: o resultado é personalizado no sentido de ser específico do casal e do descendente informados — "
    "não no sentido de incorporar o perfil familiar e ancestral completo do indivíduo.",
)

AVISO_LEGAL = (
    "AVISO: instrumento experimental de apoio à decisão no aconselhamento genético preditivo da ELA, "
    "construído com dados sintéticos e parâmetros populacionais da literatura. Não constitui diagnóstico, "
    "não substitui o julgamento clínico e não deve ser usado isoladamente em decisões sobre pacientes."
)
