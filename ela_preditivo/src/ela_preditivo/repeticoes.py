"""Transmissão do C9orf72 modelada pelo comportamento das repetições, e não só pela dosagem 0/1/2.

Direcionamento do orientador: evoluir a representação do C9orf72 para considerar **número de repetições**,
**limiar de expansão** e **antecipação**. Este módulo faz isso no nível do alelo, mantendo intactos os demais
genes e o caminho de dosagem já existente (`genotipo.vetor_dosagem` continua sendo o que alimenta a Rede
Bayesiana; nada aqui o substitui).

O que o modelo atual faz
------------------------
`genotipo._locus_laudo_c9orf72` lê o laudo laboratorial (TCC 4.2.1), classifica cada alelo pelo limiar
(`anotacao.classe_por_repeticoes`) e **colapsa** o resultado numa dosagem 0/1/2 = número de alelos expandidos.
A contagem de repetições fica registrada em `repeticoes_mae`/`repeticoes_pai`, mas não participa do cálculo.
Consequência: um alelo de 27 repetições (faixa intermediária) vira dosagem 0 e desaparece do resultado.

O que este módulo acrescenta
----------------------------
Transmissão **alelo a alelo**: cada genitor transmite um dos seus dois alelos com probabilidade 1/2, e o alelo
transmitido carrega o seu número de repetições. O descendente recebe um par de alelos, cada um com sua classe.
Isso permite:

- enumerar exatamente a distribuição dos genótipos do descendente em número de repetições, não só em dosagem;
- acompanhar os **alelos intermediários** (24–29), que a dosagem descarta, e informá-los no relatório;
- registrar o parâmetro de **antecipação** com a sua fonte e calcular, em separado, o efeito que ele teria na idade
  de início (`efeito_antecipacao`). As estimativas do pipeline **não** aplicam esse deslocamento.

**Equivalência verificada**: para um lócus bialélico com herança dominante, a probabilidade de o descendente
ser portador de pelo menos um alelo expandido calculada alelo a alelo é idêntica à fórmula de dosagem
`1 − (1 − d_m/2)(1 − d_f/2)` de `exato.prob_portador`. A representação por repetições é mais informativa, não
um resultado diferente — e `teste_equivalencia_com_dosagem` comprova isso. Por isso o núcleo estocástico não
muda: o que muda é o que se consegue descrever e relatar.

O que os dados NÃO sustentam (e por isso não foi implementado)
---------------------------------------------------------------
1. **Idade de início em função do tamanho da repetição.** A literatura é contraditória e, no conjunto, não
   sustenta uma relação utilizável: vários estudos não encontram correlação entre o tamanho medido no sangue e
   a idade de início (NORDIN et al., 2015; VAN BLITTERSWIJK et al., 2013; GIJSELINCK et al., 2016, que lista as
   tentativas anteriores sem correlação), um grupo relata correlação inversa e outros, correlação positiva.
   FOURNIER et al. (2019) concluem explicitamente que a medida no sangue **não serve** como biomarcador para
   prever o início. Soma-se a isso a instabilidade somática: o tamanho no sangue não representa o do tecido
   neural. Portanto G(t) do C9orf72 continua função do gene, não do número de repetições.
2. **Distribuição quantitativa da instabilidade intergeracional.** Há relatos qualitativos de expansão na
   transmissão (MEISLER et al., 2013; GIJSELINCK et al., 2016), mas não há, na literatura consultada, uma
   distribuição publicada do incremento de repetições por transmissão em C9orf72 que pudesse ser usada sem
   inventar parâmetros. O módulo trata o número de repetições como **estável na transmissão** e registra
   explicitamente essa hipótese; `relatorio_limitacoes` descreve que dado seria necessário para relaxá-la.
3. **Risco atribuído a alelo intermediário.** Expansões de 24–30 repetições estão associadas à ELA
   (IACOANGELI et al., 2019), mas não há penetrância publicada para essa faixa que permita atribuir risco
   quantitativo. O alelo intermediário é **rastreado e informado**, nunca convertido em risco.
4. **Dimensionamento da expansão a partir de VCF.** Um VCF de variantes curtas não mede repetições longas
   (TCC 4.2.1). O caminho secundário estilo ExpansionHunter continua existindo em `ingestao`, mas o laudo
   prevalece; sem laudo nem VCF de repetições, não há número de repetições e o módulo o diz, em vez de supor.

Referências
-----------
- DEJESUS-HERNANDEZ, M. et al. Expanded GGGGCC hexanucleotide repeat in noncoding region of C9ORF72 causes
  chromosome 9p-linked FTD and ALS. *Neuron*, v. 72, n. 2, p. 245–256, 2011.
- IACOANGELI, A. et al. C9orf72 intermediate expansions of 24–30 repeats are associated with ALS.
  *Acta Neuropathologica Communications*, v. 7, 115, 2019.
- VAN MOSSEVELDE, S. et al. Clinical evidence of disease anticipation in families segregating a C9orf72 repeat
  expansion. *JAMA Neurology*, v. 74, n. 4, p. 445–452, 2017.
- GIJSELINCK, I. et al. The C9orf72 repeat size correlates with onset age of disease, DNA methylation and
  transcriptional downregulation of the promoter. *Molecular Psychiatry*, v. 21, p. 1112–1124, 2016.
- FOURNIER, C. et al. Relations between C9orf72 expansion size in blood, age at onset, age at collection and
  transmission across generations in patients and presymptomatic carriers. *Neurobiology of Aging*, v. 74,
  p. 234.e1–234.e8, 2019.
- MEISLER, M. H. et al. C9ORF72 expansion in a family with bipolar disorder. *Bipolar Disorders*, v. 15, n. 3,
  p. 326–332, 2013.
"""

from __future__ import annotations

from dataclasses import dataclass
from itertools import product

import numpy as np
import pandas as pd

from . import anotacao
from .calibracao import Parametros
from .exato import prob_portador

GENE = "C9orf72"
# Classe de cada alelo, na ordem de gravidade. Os limiares em si vêm do YAML (limiar_repeticoes_c9orf72),
# via `anotacao.classe_por_repeticoes`; este módulo não define limiar próprio.
CLASSES = ("normal", "intermediaria", "risco")
ROTULO_CLASSE = {
    "normal": "normal",
    "intermediaria": "intermediária",
    "risco": "expandida (patogênica)",
    "nao_dimensionado": "não dimensionada",
}


@dataclass(frozen=True)
class Alelo:
    """Um alelo do lócus GGGGCC do C9orf72.

    `repeticoes = None` significa alelo **não dimensionado**: o laudo informou só o maior alelo, e do outro se
    sabe apenas que não é expandido. Nesse caso a classe é "normal" e nenhum número é atribuído — o artefato
    não inventa uma contagem (o valor modal populacional é 2 repetições, mas isso é a moda da população, não a
    medida deste indivíduo).
    """

    repeticoes: int | None
    classe: str

    @property
    def expandido(self) -> bool:
        return self.classe == "risco"

    @property
    def intermediario(self) -> bool:
        return self.classe == "intermediaria"

    def __str__(self) -> str:
        n = "não dimensionado" if self.repeticoes is None else f"{self.repeticoes} repetições"
        return f"{n} ({ROTULO_CLASSE[self.classe]})"


def limiares(parametros: Parametros, tabela: pd.DataFrame | None = None) -> tuple[int, int]:
    """(limiar patogênico, limiar intermediário) do YAML, pela mesma rota que `genotipo` já usa."""
    lim = {**anotacao.LIMIAR_PADRAO, **(parametros.limiar_repeticoes or {})}
    tabela = anotacao.carregar_tabela_curada() if tabela is None else tabela
    patogenico = anotacao.limiar_patogenico_repeticao(tabela, GENE, lim)
    return int(patogenico), int(lim.get("intermediario", 24))


def alelos_do_laudo(valor, parametros: Parametros, tabela: pd.DataFrame | None = None) -> tuple[Alelo, Alelo]:
    """Laudo de um genitor → par de alelos classificados.

    Aceita o mesmo formato de `genotipo.interpretar_laudo_c9orf72`: None, um inteiro (maior alelo) ou um par.
    Com um só valor, o segundo alelo fica como não dimensionado e classificado como normal.
    """
    pat, inter = limiares(parametros, tabela)

    def _alelo(n):
        if n is None:
            return Alelo(None, "normal")
        return Alelo(int(n), anotacao.classe_por_repeticoes(int(n), pat, inter))

    if valor is None or (isinstance(valor, float) and np.isnan(valor)):
        return _alelo(None), _alelo(None)
    if isinstance(valor, (list, tuple)):
        nums = [int(x) for x in valor if x is not None and not (isinstance(x, float) and np.isnan(x))]
    else:
        nums = [int(valor)]
    if not nums:
        return _alelo(None), _alelo(None)
    if len(nums) == 1:
        return _alelo(nums[0]), _alelo(None)
    if len(nums) > 2:
        raise ValueError(f"um lócus tem no máximo 2 alelos; o laudo trouxe {len(nums)}")
    return _alelo(nums[0]), _alelo(nums[1])


def dosagem(alelos: tuple[Alelo, Alelo]) -> int:
    """Dosagem 0/1/2 equivalente: número de alelos expandidos (é o que `genotipo` calcula hoje)."""
    return sum(1 for a in alelos if a.expandido)


# ---------------------------------------------------------------------------
# Transmissão alelo a alelo
# ---------------------------------------------------------------------------
def distribuicao_transmissao(alelos_mae: tuple[Alelo, Alelo], alelos_pai: tuple[Alelo, Alelo]) -> pd.DataFrame:
    """Distribuição exata do genótipo do descendente, alelo a alelo.

    Cada genitor transmite um dos seus dois alelos com probabilidade 1/2 (segregação mendeliana), e o alelo
    transmitido conserva o seu número de repetições (hipótese de estabilidade na transmissão — ver a nota 2 do
    cabeçalho do módulo). Os quatro genótipos possíveis são enumerados com suas probabilidades.
    """
    linhas = []
    for (im, am), (ip, ap) in product(enumerate(alelos_mae), enumerate(alelos_pai)):
        expandidos = int(am.expandido) + int(ap.expandido)
        intermediarios = int(am.intermediario) + int(ap.intermediario)
        linhas.append(
            {
                "alelo_materno": str(am),
                "alelo_paterno": str(ap),
                "repeticoes_materno": am.repeticoes,
                "repeticoes_paterno": ap.repeticoes,
                "probabilidade": 0.25,
                "alelos_expandidos": expandidos,
                "alelos_intermediarios": intermediarios,
                "portador": expandidos >= 1,
                "maior_alelo": max([r for r in (am.repeticoes, ap.repeticoes) if r is not None], default=None),
            }
        )
    df = pd.DataFrame(linhas)
    # genótipos idênticos (ex.: genitor homozigoto) somam probabilidade
    chaves = [
        "alelo_materno",
        "alelo_paterno",
        "repeticoes_materno",
        "repeticoes_paterno",
        "alelos_expandidos",
        "alelos_intermediarios",
        "portador",
        "maior_alelo",
    ]
    return (
        df.groupby(chaves, dropna=False, as_index=False, sort=False)
        .probabilidade.sum()
        .sort_values("probabilidade", ascending=False)
        .reset_index(drop=True)
    )


def resumo_transmissao(alelos_mae: tuple[Alelo, Alelo], alelos_pai: tuple[Alelo, Alelo]) -> dict:
    """Probabilidades agregadas do descendente, a partir da distribuição alelo a alelo."""
    d = distribuicao_transmissao(alelos_mae, alelos_pai)
    p_portador = float(d.loc[d.portador, "probabilidade"].sum())
    p_inter_sem_exp = float(d.loc[(~d.portador) & (d.alelos_intermediarios > 0), "probabilidade"].sum())
    return {
        "p_portador_alelo_a_alelo": p_portador,
        "p_dois_alelos_expandidos": float(d.loc[d.alelos_expandidos == 2, "probabilidade"].sum()),
        "p_apenas_alelo_intermediario": p_inter_sem_exp,
        "p_nenhum_alelo_de_risco": float(d.loc[(~d.portador) & (d.alelos_intermediarios == 0), "probabilidade"].sum()),
        "dosagem_mae": dosagem(alelos_mae),
        "dosagem_pai": dosagem(alelos_pai),
        "maior_alelo_materno": alelos_mae[0].repeticoes if alelos_mae[0].expandido else None,
        "maior_alelo_paterno": alelos_pai[0].repeticoes if alelos_pai[0].expandido else None,
    }


def teste_equivalencia_com_dosagem(
    alelos_mae: tuple[Alelo, Alelo], alelos_pai: tuple[Alelo, Alelo], heranca: str = "dominante"
) -> dict:
    """Confere que o modelo alelo a alelo reproduz exatamente a fórmula de dosagem já usada pelo artefato.

    É a garantia de preservação: a representação por repetições é mais informativa, mas não muda o número que
    o artefato publica para P(portador).
    """
    r = resumo_transmissao(alelos_mae, alelos_pai)
    exato = prob_portador(r["dosagem_mae"], r["dosagem_pai"], heranca)
    return {
        "p_portador_alelo_a_alelo": r["p_portador_alelo_a_alelo"],
        "p_portador_por_dosagem": float(exato),
        "diferenca_absoluta": abs(r["p_portador_alelo_a_alelo"] - float(exato)),
        "equivalente": abs(r["p_portador_alelo_a_alelo"] - float(exato)) < 1e-12,
    }


def simular_transmissao(
    alelos_mae: tuple[Alelo, Alelo], alelos_pai: tuple[Alelo, Alelo], n: int = 10_000, seed: int = 42
) -> pd.DataFrame:
    """Versão Monte Carlo da transmissão alelo a alelo, no mesmo estilo do núcleo estocástico do artefato."""
    rng = np.random.default_rng(seed)
    im = rng.integers(0, 2, n)
    ip = rng.integers(0, 2, n)
    exp_m = np.array([a.expandido for a in alelos_mae])[im]
    exp_p = np.array([a.expandido for a in alelos_pai])[ip]
    int_m = np.array([a.intermediario for a in alelos_mae])[im]
    int_p = np.array([a.intermediario for a in alelos_pai])[ip]
    rep = np.array([-1 if a.repeticoes is None else a.repeticoes for a in alelos_mae])[im]
    rep_p = np.array([-1 if a.repeticoes is None else a.repeticoes for a in alelos_pai])[ip]
    return pd.DataFrame(
        {
            "repeticoes_materno": np.where(rep < 0, np.nan, rep),
            "repeticoes_paterno": np.where(rep_p < 0, np.nan, rep_p),
            "alelos_expandidos": exp_m.astype(int) + exp_p.astype(int),
            "alelos_intermediarios": int_m.astype(int) + int_p.astype(int),
            "portador": exp_m | exp_p,
        }
    )


# ---------------------------------------------------------------------------
# Antecipação
# ---------------------------------------------------------------------------
def parametros_antecipacao(parametros: Parametros) -> dict:
    """Lê o bloco opcional `antecipacao` do C9orf72 no YAML.

    Formato esperado (em `genes.C9orf72.antecipacao`, que `carregar_parametros` entrega em `extras`):

    ```yaml
    antecipacao:
      ativo: false                 # só muda como o relatório descreve o parâmetro
      anos_por_geracao: 5.4
      citacao: "VAN MOSSEVELDE et al., 2017 ..."
      confirmar: true
    ```

    Devolve sempre um dicionário; `ativo: false` ou bloco ausente ⇒ deslocamento 0. O deslocamento devolvido aqui é
    usado por `distribuicao_com_antecipacao` e `efeito_antecipacao`; `pipeline.executar` não o aplica às estimativas.
    """
    bloco = dict((parametros.genes[GENE].extras or {}).get("antecipacao") or {})
    ativo = bool(bloco.get("ativo", False))
    anos = float(bloco.get("anos_por_geracao", 0.0))
    return {
        "ativo": ativo,
        "anos_por_geracao": anos,
        "deslocamento_anos": -anos if ativo else 0.0,  # antecipação adianta o início: deslocamento negativo
        "citacao": bloco.get("citacao", ""),
        "confirmar": bool(bloco.get("confirmar", True)),
        "configurado": bool(bloco),
    }


def distribuicao_com_antecipacao(parametros: Parametros, sexo: str | None = None):
    """G(t) do C9orf72 com o deslocamento de antecipação aplicado, se e só se ele estiver ativo no YAML.

    Com `ativo: false` devolve exatamente a mesma distribuição de hoje — a função é segura de chamar. Serve à
    comparação de `efeito_antecipacao`; as camadas de simulação, sobrevivência e validação não a usam.
    """
    base = parametros.genes[GENE].distribuicao_sexo(sexo)
    a = parametros_antecipacao(parametros)
    return base.deslocar(a["deslocamento_anos"]) if a["deslocamento_anos"] else base


def efeito_antecipacao(parametros: Parametros, sexo: str | None = None) -> pd.DataFrame:
    """Comparação explícita: idade mediana de início com e sem o deslocamento de antecipação."""
    a = parametros_antecipacao(parametros)
    base = parametros.genes[GENE].distribuicao_sexo(sexo)
    com = base.deslocar(-a["anos_por_geracao"]) if a["anos_por_geracao"] else base
    return pd.DataFrame(
        [
            {
                "cenario": "sem antecipação (comportamento atual do artefato)",
                "idade_mediana_anos": round(base.mediana, 2),
                "idade_p10_anos": round(float(base.ppf(0.10)), 2),
                "idade_p90_anos": round(float(base.ppf(0.90)), 2),
                "ativo": not a["ativo"],
            },
            {
                "cenario": f"com antecipação de {a['anos_por_geracao']:.1f} ano(s) por geração",
                "idade_mediana_anos": round(com.mediana, 2),
                "idade_p10_anos": round(float(com.ppf(0.10)), 2),
                "idade_p90_anos": round(float(com.ppf(0.90)), 2),
                "ativo": a["ativo"],
            },
        ]
    )


# ---------------------------------------------------------------------------
# Relatórios de diagnóstico
# ---------------------------------------------------------------------------
def tabela_alelos(
    laudo: dict | None, parametros: Parametros, tabela: pd.DataFrame | None = None, parentes=None
) -> pd.DataFrame:
    """Uma linha por alelo de cada genitor, com contagem, classe e o limiar que a determinou.

    `parentes`: [(chave no laudo, rótulo), ...] quando o laudo é de avô, avó, tio ou tia (linhagem reconstruída); a
    tabela passa a ser listada por parente, na coluna `parente`. Sem ele, mãe e pai, na coluna `genitor`.
    """
    pat, inter = limiares(parametros, tabela)
    linhas = []
    coluna = "parente" if parentes else "genitor"
    for lado, rotulo in parentes or (("mae", "mãe"), ("pai", "pai")):
        valor = (laudo or {}).get(lado)
        alelos = alelos_do_laudo(valor, parametros, tabela)
        for i, a in enumerate(alelos, start=1):
            linhas.append(
                {
                    coluna: rotulo,
                    "alelo": i,
                    "repeticoes": a.repeticoes,
                    "classe": ROTULO_CLASSE["nao_dimensionado" if a.repeticoes is None else a.classe],
                    "conta_como_risco": a.expandido,
                    "origem": "laudo laboratorial" if valor is not None else "sem laudo informado",
                }
            )
    df = pd.DataFrame(linhas)
    df.attrs["limiar_patogenico"] = pat
    df.attrs["limiar_intermediario"] = inter
    return df


def relatorio_limitacoes(parametros: Parametros, laudo: dict | None = None) -> pd.DataFrame:
    """O que a modelagem por repetições consegue e o que não consegue sustentar com os dados disponíveis."""
    pat, inter = limiares(parametros)
    a = parametros_antecipacao(parametros)
    tem_laudo = bool(laudo)
    return pd.DataFrame(
        [
            {
                "aspecto": "número de repetições",
                "situacao": ("disponível pelo laudo laboratorial" if tem_laudo else "ausente: nenhum laudo informado"),
                "o_que_o_artefato_faz": (
                    "classifica cada alelo pelo limiar e transmite alelo a alelo, conservando a contagem"
                ),
                "limitacao": (
                    "um VCF de variantes curtas não dimensiona a expansão (TCC 4.2.1); sem laudo não há contagem "
                    "e o lócus só entra se o caminho secundário de VCF de repetições trouxer a informação"
                ),
            },
            {
                "aspecto": "limiar de expansão",
                "situacao": f"patogênico a partir de {pat} repetições; faixa intermediária de {inter} a {pat - 1}",
                "o_que_o_artefato_faz": "classifica o alelo e só conta como risco o que está na faixa patogênica",
                "limitacao": (
                    "expansões intermediárias (24–30) estão associadas à ELA (IACOANGELI et al., 2019), mas não há "
                    "penetrância publicada para essa faixa: o alelo intermediário é informado, nunca convertido em risco"
                ),
            },
            {
                "aspecto": "idade de início em função do tamanho da repetição",
                "situacao": "não modelada",
                "o_que_o_artefato_faz": "G(t) do C9orf72 continua função do gene, não do número de repetições",
                "limitacao": (
                    "a literatura é contraditória e, no conjunto, não sustenta a relação; a medida no sangue não "
                    "serve como preditor do início (FOURNIER et al., 2019), e a instabilidade somática faz o "
                    "tamanho no sangue divergir do tecido neural"
                ),
            },
            {
                "aspecto": "instabilidade intergeracional",
                "situacao": "não modelada quantitativamente",
                "o_que_o_artefato_faz": ("supõe o número de repetições estável na transmissão e declara a hipótese"),
                "limitacao": (
                    "há relatos qualitativos de expansão na transmissão, mas não uma distribuição publicada do "
                    "incremento por transmissão em C9orf72; para relaxar a hipótese seria preciso uma coorte com "
                    "dimensionamento do repeat em pares pai-filho"
                ),
            },
            {
                "aspecto": "antecipação",
                "situacao": (
                    f"parâmetro marcado como ATIVO no YAML ({a['anos_por_geracao']:.1f} ano(s) por geração), "
                    "sem efeito nas estimativas"
                    if a["ativo"]
                    else (
                        f"parâmetro disponível e DESLIGADO ({a['anos_por_geracao']:.1f} ano(s) por geração no YAML)"
                        if a["configurado"]
                        else "não configurado no YAML"
                    )
                ),
                "o_que_o_artefato_faz": (
                    "registra o parâmetro com a fonte e mostra, em tabela à parte, a idade de início com e sem o "
                    "deslocamento; as estimativas de idade de início não aplicam o deslocamento, com o parâmetro "
                    "ativo ou desligado"
                ),
                "limitacao": (
                    "a evidência clínica é de uma coorte (VAN MOSSEVELDE et al., 2017) e os próprios autores "
                    "registram que viés de recordação e fatores de geração podem superestimar a antecipação; os "
                    "pares pai-filho com portador confirmado eram poucos demais para conclusão firme. Por isso o "
                    "parâmetro vem desligado por padrão e marcado para confirmação"
                ),
            },
        ]
    )
