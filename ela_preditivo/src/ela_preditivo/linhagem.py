"""Linhagens materna e paterna reconstruídas a partir de parentes, quando o genitor não tem VCF.

Motivação: no aconselhamento genético real o VCF dos dois genitores nem sempre existe — um deles pode ter
falecido, ou só há material de um avô, de uma avó, ou de um tio ou tia. Este módulo permite que a análise
prossiga com o que existe, sem mudar o modelo e sem inventar parâmetro.

A ideia em uma linha
--------------------
Em todo o núcleo estocástico a transmissão aparece como uma única probabilidade de Bernoulli: o descendente
recebe o alelo de risco de cada linhagem com probabilidade τ. Com o genótipo do próprio genitor conhecido,
τ = dosagem/2 — é o que o artefato sempre fez. Com o genitor desconhecido, basta **marginalizar sobre o
genótipo não observado dele**, e o resultado continua sendo um único τ. Nada mais no modelo muda.

Por que a marginalização é exata
--------------------------------
O descendente recebe exatamente um alelo de cada linhagem, e nenhuma outra variável do modelo depende do
genótipo do genitor. Logo, para o alelo A que vem daquela linhagem:

    P(A = 1) = Σ_k P(D_genitor = k) · k/2 = E[D_genitor] / 2

Não é aproximação: é a marginalização exata do nó não observado do DAG (propriedade de Markov do pedigree).

Tabela de τ por configuração
----------------------------
| O que se tem daquela linhagem            | E[D_genitor] | τ              |
|------------------------------------------|--------------|----------------|
| o próprio genitor, dosagem d             | d            | d/2            |
| um avô ou avó, dosagem d                 | d/2          | d/4            |
| avô e avó, dosagens d₁ e d₂              | (d₁+d₂)/2    | (d₁+d₂)/4      |
| tio ou tia portador, dosagem d ≥ 1       | d/2          | d/4            |
| nada                                     | —            | 0 (com aviso)  |

Todas as linhas obedecem a uma fórmula só: **τ = (D/2) · f**, com D = soma das dosagens das fontes daquela
linhagem e f = 1 para o próprio genitor, 1/2 para a geração dos avós (avô, avó, tio ou tia).

Tio ou tia portador cai na mesma conta que um avô: se o tio carrega a variante e ela foi herdada, um dos avós
é portador obrigatório, o genitor é portador com probabilidade 1/2 e transmite com probabilidade 1/2 — τ = 1/4,
igual a um avô heterozigoto.

Regra de prioridade dentro de uma linhagem
------------------------------------------
1. **o próprio genitor**, se houver VCF dele;
2. senão, **avô e/ou avó** daquela linhagem;
3. senão, **tio ou tia** daquela linhagem, e apenas se for portador;
4. senão, τ = 0, com aviso de que não há informação genética daquela linhagem.

Quando o genitor tem VCF, os parentes daquela linhagem **não acrescentam nada** e não entram no cálculo: é a
propriedade de Markov do pedigree — o alelo do descendente depende apenas do genótipo do genitor. Isso é
registrado no relatório em vez de simplesmente ignorar os arquivos enviados.

O que NÃO é feito, e por quê
----------------------------
- **Tio ou tia não portador não é usado como evidência.** Tratar "o tio não tem a variante" como informação
  exige uma priori sobre o genótipo dos avós, que por sua vez exige a frequência alélica populacional da
  variante. Para variantes patogênicas raras de ELA essa frequência é desconhecida ou ausente da base de
  anotação, e arbitrá-la mudaria o resultado sem fundamento. O arquivo é lido, o parente é listado, e fica
  registrado que ele não alterou o cálculo.
- **Laudo do C9orf72 de parente que ficou fora do cálculo não é aproveitado.** A regra de prioridade vale por
  linhagem, e a expansão não é lida do VCF: se o genitor tem VCF mas não tem laudo, e o laudo existe só para um
  avô, avó, tio ou tia, o C9orf72 dessa linhagem não é avaliado. O caso é avisado na tela e no relatório.
- **Verossimilhança completa de pedigree** (peeling de Elston-Stewart, com todos os parentes entrando como
  evidência simultânea em vez de por prioridade, e com prioris de fundador) fica como trabalho futuro.
- **Irmãos, meio-irmãos, primos, bisavós e consanguinidade** não são modelados.
- **Variante de novo** não é considerada: supõe-se que a variante encontrada num parente foi herdada.

Hipóteses declaradas
--------------------
- O avô ou a avó cujo VCF não foi enviado é tratado como não portador (dosagem 0). É a hipótese usual para
  variante rara e é conservadora: não infla o risco.
- A variante segrega de um único avô por linhagem (variante rara, sem consanguinidade declarada).
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd

from . import genotipo, repeticoes
from .calibracao import Parametros
from .exato import prob_portador_tau

# parentesco -> (linhagem, rótulo legível, geração, fator f sobre D/2)
PARENTESCOS: dict[str, tuple[str, str, int, float]] = {
    "mae": ("materna", "mãe", 1, 1.0),
    "pai": ("paterna", "pai", 1, 1.0),
    "avo_materna": ("materna", "avó materna", 2, 0.5),
    "avo_materno": ("materna", "avô materno", 2, 0.5),
    "avo_paterna": ("paterna", "avó paterna", 2, 0.5),
    "avo_paterno": ("paterna", "avô paterno", 2, 0.5),
    "tio_materno": ("materna", "tio ou tia materno(a)", 2, 0.5),
    "tio_paterno": ("paterna", "tio ou tia paterno(a)", 2, 0.5),
}
LINHAGENS = ("materna", "paterna")
GENITOR_DA_LINHAGEM = {"materna": "mae", "paterna": "pai"}


class ErroLinhagem(ValueError):
    """Conjunto de parentes recusado. `problemas` traz uma mensagem por inconsistência."""

    def __init__(self, problemas: list[str]):
        self.problemas = list(problemas)
        super().__init__("; ".join(self.problemas))


@dataclass(eq=False)  # identidade, não igualdade: o campo `anotadas` é um DataFrame
class Familiar:
    """Um parente com VCF (já lido e anotado) e, opcionalmente, laudo de repetições do C9orf72."""

    parentesco: str
    anotadas: pd.DataFrame
    arquivo: str = ""
    laudo_c9orf72: object = None

    def __post_init__(self):
        if self.parentesco not in PARENTESCOS:
            raise ErroLinhagem(
                [f"parentesco desconhecido: {self.parentesco!r}; aceitos: {', '.join(sorted(PARENTESCOS))}"]
            )

    @property
    def linhagem(self) -> str:
        return PARENTESCOS[self.parentesco][0]

    @property
    def rotulo(self) -> str:
        return PARENTESCOS[self.parentesco][1]

    @property
    def geracao(self) -> int:
        return PARENTESCOS[self.parentesco][2]

    @property
    def fator(self) -> float:
        return PARENTESCOS[self.parentesco][3]

    @property
    def e_genitor(self) -> bool:
        return self.geracao == 1

    @property
    def e_tio(self) -> bool:
        return self.parentesco.startswith("tio_")


@dataclass
class FonteLinhagem:
    """Como uma linhagem foi resolvida: quais parentes a sustentam e com que fator."""

    linhagem: str
    fontes: list[Familiar] = field(default_factory=list)
    ignorados: list[Familiar] = field(default_factory=list)
    motivo_ignorados: str = ""

    @property
    def fator(self) -> float:
        return self.fontes[0].fator if self.fontes else 1.0

    @property
    def rotulo(self) -> str:
        if not self.fontes:
            return "sem informação"
        return " + ".join(f.rotulo for f in self.fontes)

    @property
    def tem_dados(self) -> bool:
        return bool(self.fontes)


def validar_parentescos(familiares: list[Familiar]) -> None:
    """Recusa combinações impossíveis antes de qualquer cálculo."""
    problemas = []
    contagem: dict[str, int] = {}
    for f in familiares:
        contagem[f.parentesco] = contagem.get(f.parentesco, 0) + 1
    for p, n in contagem.items():
        if n > 1:
            problemas.append(f"{PARENTESCOS[p][1]}: {n} arquivos com o mesmo parentesco; esperado no máximo 1")
    if not familiares:
        problemas.append("nenhum arquivo VCF enviado")
    if problemas:
        raise ErroLinhagem(problemas)


def resolver_fontes(familiares: list[Familiar]) -> dict[str, FonteLinhagem]:
    """Aplica a regra de prioridade e devolve, por linhagem, quem sustenta o cálculo e quem foi ignorado."""
    validar_parentescos(familiares)
    saida = {}
    for linhagem in LINHAGENS:
        do_lado = [f for f in familiares if f.linhagem == linhagem]
        genitor = [f for f in do_lado if f.e_genitor]
        avos = [f for f in do_lado if f.geracao == 2 and not f.e_tio]
        tios = [f for f in do_lado if f.e_tio]
        fonte = FonteLinhagem(linhagem)
        if genitor:
            fonte.fontes = genitor
            fonte.ignorados = avos + tios
            if fonte.ignorados:
                fonte.motivo_ignorados = (
                    "o genótipo do genitor é conhecido e determina sozinho o alelo transmitido "
                    "(propriedade de Markov do pedigree): parentes dessa linhagem não acrescentam informação "
                    "sobre as variantes lidas do VCF"
                )
        elif avos:
            fonte.fontes = avos
            fonte.ignorados = tios
            if tios:
                fonte.motivo_ignorados = (
                    "os avós desta linhagem são fonte mais direta que tio ou tia; para não contar a mesma "
                    "informação duas vezes, apenas os avós entram no cálculo"
                )
        elif tios:
            fonte.fontes = tios
        saida[linhagem] = fonte
    return saida


# ---------------------------------------------------------------------------
# Dosagens por lócus, a partir dos quadros anotados
# ---------------------------------------------------------------------------
def _dosagens_por_locus(anotadas: pd.DataFrame) -> dict[str, int]:
    """{rótulo da variante: dosagem} para um parente.

    A chave é o mesmo rótulo que `genotipo.vetor_dosagem` grava na coluna `variante` (`nome_curto` quando a
    anotação o traz, senão a chave do lócus), para que o casamento com as linhas do vetor seja exato.
    """
    sel = anotadas[anotadas.aprovado & (anotadas.classe == "risco") & anotadas.gene.notna()]
    saida: dict[str, int] = {}
    for _, v in sel.iterrows():
        rotulo = v.nome_curto or genotipo._chave(v)
        dose = int(v.dosagem) if pd.notna(v.dosagem) else 0
        saida[rotulo] = min(2, saida.get(rotulo, 0) + dose)
    return saida


def _dosagem_expansao(familiar: Familiar, parametros: Parametros, tabela: pd.DataFrame | None) -> int:
    """Nº de alelos expandidos do C9orf72 no laudo desse parente (0 se não houver laudo)."""
    if familiar.laudo_c9orf72 is None:
        return 0
    alelos = repeticoes.alelos_do_laudo(familiar.laudo_c9orf72, parametros, tabela)
    return repeticoes.dosagem(alelos)


def _laudo_sintetico(fontes: dict[str, FonteLinhagem]) -> dict | None:
    """Laudo no formato que `genotipo.vetor_dosagem` espera ({"mae": ..., "pai": ...}).

    Mapeia a fonte de cada linhagem para o respectivo lugar de genitor, para que a descoberta do lócus de
    expansão e a sua classificação pela tabela de anotação continuem sendo feitas pelo código existente. O τ
    final não vem daqui: é recalculado em `vetor_linhagens` a partir das dosagens de cada parente.

    Com mais de uma fonte com laudo na mesma linhagem (avó e avô), representa a linhagem o laudo de maior alelo:
    basta um parente com alelo expandido para o lócus existir, qualquer que seja a ordem em que os arquivos chegaram.
    """
    laudo = {}
    for linhagem, fonte in fontes.items():
        com_laudo = [f for f in fonte.fontes if f.laudo_c9orf72 is not None]
        if com_laudo:
            maior = max(com_laudo, key=lambda f: genotipo.interpretar_laudo_c9orf72(f.laudo_c9orf72)[1] or 0)
            laudo[GENITOR_DA_LINHAGEM[linhagem]] = maior.laudo_c9orf72
    return laudo or None


def _quadro_da_linhagem(fonte: FonteLinhagem, modelo: pd.DataFrame | None = None) -> pd.DataFrame:
    """Quadro anotado que representa a linhagem para a descoberta de lóci (concatena as fontes).

    Linhagem sem nenhum parente devolve um quadro vazio com as mesmas colunas e tipos de um quadro anotado,
    para que ingestão, indicadores de qualidade e perfil de variantes continuem funcionando sem caso especial.
    """
    if not fonte.fontes:
        if modelo is None:
            return pd.DataFrame(columns=["aprovado", "classe", "gene", "dosagem", "motivo_reprovacao"])
        return modelo.iloc[0:0].copy()
    if len(fonte.fontes) == 1:
        return fonte.fontes[0].anotadas
    return pd.concat([f.anotadas for f in fonte.fontes], ignore_index=True)


# ---------------------------------------------------------------------------
# Vetor de dosagens com τ por linhagem
# ---------------------------------------------------------------------------
def vetor_linhagens(
    familiares: list[Familiar],
    parametros: Parametros,
    tabela: pd.DataFrame | None = None,
) -> tuple[pd.DataFrame, dict[str, FonteLinhagem]]:
    """Vetor de dosagens com as colunas de sempre, mais `tau_mae`/`tau_pai` e a origem de cada linhagem.

    Quando os parentes são exatamente mãe e pai, delega a `genotipo.vetor_dosagem` sem qualquer alteração e
    deixa τ implícito (= dosagem/2), de modo que o caminho clássico do artefato permanece bit a bit o mesmo.
    """
    fontes = resolver_fontes(familiares)
    laudo = _laudo_sintetico(fontes)
    modelo = familiares[0].anotadas
    quadro_m = _quadro_da_linhagem(fontes["materna"], modelo)
    quadro_p = _quadro_da_linhagem(fontes["paterna"], modelo)
    vetor = genotipo.vetor_dosagem(quadro_m, quadro_p, parametros, laudo_c9orf72=laudo, tabela=tabela)

    classico = {f.parentesco for f in familiares} == {"mae", "pai"}
    if classico:
        vetor["tau_mae"] = np.nan  # implícito: dosagem/2, como sempre
        vetor["tau_pai"] = np.nan
        vetor["origem_mae"] = "mãe"
        vetor["origem_pai"] = "pai"
        vetor["fator_mae"] = 1.0
        vetor["fator_pai"] = 1.0
        return vetor, fontes

    # dosagem de cada parente, por lócus; a expansão do C9orf72 vem do laudo, não do VCF (TCC 4.2.1)
    por_familiar = {id(f): _dosagens_por_locus(f.anotadas) for f in familiares}
    expansao = {id(f): _dosagem_expansao(f, parametros, tabela) for f in familiares}

    taus, origens, fatores, dosagens_linhagem = {}, {}, {}, {}
    for linhagem, fonte in fontes.items():
        lado = GENITOR_DA_LINHAGEM[linhagem]
        fator = fonte.fator
        tau_locus, dose_locus = {}, {}
        for _, linha in vetor.iterrows():
            # Soma das dosagens das fontes desta linhagem neste lócus. A expansão do C9orf72 vem do laudo
            # (TCC 4.2.1), nunca do VCF. Tio ou tia não portador soma 0 e, por isso, não desloca o resultado —
            # é exatamente o comportamento pretendido (ver cabeçalho do módulo).
            total = sum(
                expansao[id(f)] if linha.tipo == "repeticao" else por_familiar[id(f)].get(linha.variante, 0)
                for f in fonte.fontes
            )
            dose_locus[linha.variante] = total
            tau_locus[linha.variante] = min(1.0, (total / 2.0) * fator)
        taus[lado] = tau_locus
        dosagens_linhagem[lado] = dose_locus
        fatores[lado] = fator
        origens[lado] = fonte.rotulo

    vetor["tau_mae"] = [taus["mae"][v] for v in vetor.variante]
    vetor["tau_pai"] = [taus["pai"][v] for v in vetor.variante]
    vetor["origem_mae"] = origens["mae"]
    vetor["origem_pai"] = origens["pai"]
    vetor["fator_mae"] = fatores["mae"]
    vetor["fator_pai"] = fatores["pai"]
    vetor["dosagem_linhagem_mae"] = [dosagens_linhagem["mae"][v] for v in vetor.variante]
    vetor["dosagem_linhagem_pai"] = [dosagens_linhagem["pai"][v] for v in vetor.variante]
    # P(portador) recalculada a partir de τ; lócus descartado continua sem valor
    vetor["p_portador_exato"] = [
        np.nan if bool(l.descartado) else prob_portador_tau(l.tau_mae, l.tau_pai, l.heranca) for l in vetor.itertuples()
    ]
    return vetor, fontes


# ---------------------------------------------------------------------------
# Tabelas para o relatório
# ---------------------------------------------------------------------------
def tabela_linhagens(fontes: dict[str, FonteLinhagem], vetor: pd.DataFrame) -> pd.DataFrame:
    """Como cada linhagem foi resolvida, com a conta de τ explicitada lócus a lócus."""
    linhas = []
    for linhagem, fonte in fontes.items():
        lado = GENITOR_DA_LINHAGEM[linhagem]
        for _, l in vetor.iterrows():
            tau = l.get(f"tau_{lado}")
            dose = l.get(f"dosagem_linhagem_{lado}")
            fator = l.get(f"fator_{lado}", 1.0)
            if tau is None or (isinstance(tau, float) and np.isnan(tau)):
                tau = (l[f"dosagem_{lado}"] or 0) / 2.0
                dose = l[f"dosagem_{lado}"]
                fator = 1.0
            linhas.append(
                {
                    "linhagem": linhagem,
                    "variante": l.variante,
                    "origem": fonte.rotulo,
                    "geracao_da_fonte": (
                        "genitor"
                        if fonte.fontes and fonte.fontes[0].e_genitor
                        else "avós/tios" if fonte.tem_dados else "—"
                    ),
                    "dosagem_somada_das_fontes": dose,
                    "fator_de_geracao": fator,
                    "tau_probabilidade_de_transmissao": round(float(tau), 6),
                    "conta": (
                        f"τ = ({dose}/2) × {fator:g} = {float(tau):.4g}"
                        if fonte.tem_dados
                        else "τ = 0 (sem informação genética desta linhagem)"
                    ),
                }
            )
    return pd.DataFrame(linhas)


def quadros_por_linhagem(fontes: dict[str, FonteLinhagem], familiares: list[Familiar]) -> dict[str, pd.DataFrame]:
    """Quadro anotado representativo de cada linhagem, na chave que o pipeline usa ("mae"/"pai")."""
    modelo = familiares[0].anotadas
    return {GENITOR_DA_LINHAGEM[linhagem]: _quadro_da_linhagem(fonte, modelo) for linhagem, fonte in fontes.items()}


def avisos(fontes: dict[str, FonteLinhagem], familiares: list[Familiar]) -> list[str]:
    """Avisos que a tela e o relatório devem mostrar sobre como as linhagens foram montadas."""
    msgs = []
    for linhagem, fonte in fontes.items():
        if not fonte.tem_dados:
            msgs.append(
                f"Linhagem {linhagem}: nenhum arquivo enviado. A transmissão por essa via é tratada como ausente "
                "(τ = 0) — o risco estimado cobre apenas a outra linhagem, e pode estar subestimado se houver "
                "variante de risco desse lado."
            )
            continue
        if not fonte.fontes[0].e_genitor:
            msgs.append(
                f"Linhagem {linhagem}: o genitor não tem VCF; a transmissão foi reconstruída a partir de "
                f"{fonte.rotulo}, marginalizando o genótipo não observado do genitor (τ = dosagem/4 em vez de "
                "dosagem/2). A estimativa é exata sob as hipóteses declaradas, mas é menos informativa do que "
                "teria sido com o VCF do próprio genitor."
            )
        if fonte.ignorados:
            nomes = ", ".join(f.rotulo for f in fonte.ignorados)
            msgs.append(f"Linhagem {linhagem}: {nomes} não entrou no cálculo — {fonte.motivo_ignorados}.")
            # A expansão do C9orf72 não é lida do VCF (TCC 4.2.1): o arquivo de quem sustenta a linhagem não diz nada
            # sobre ela. Se o laudo existe só para um parente que ficou fora do cálculo, o C9orf72 dessa linhagem
            # não foi avaliado, e isso precisa ser dito em vez de coberto pelo aviso geral acima.
            com_laudo = [f for f in fonte.ignorados if f.laudo_c9orf72 is not None]
            if com_laudo and not any(f.laudo_c9orf72 is not None for f in fonte.fontes):
                msgs.append(
                    f"Linhagem {linhagem}: o laudo de repetições do C9orf72 de "
                    f"{', '.join(f.rotulo for f in com_laudo)} não foi usado. A linhagem é sustentada por "
                    f"{fonte.rotulo}, sem laudo, e o VCF não detecta a expansão (TCC 4.2.1): o C9orf72 dessa linhagem "
                    "não foi avaliado, e o risco pode estar subestimado se houver expansão desse lado. Para avaliá-lo, "
                    f"informe o laudo de repetições de {fonte.rotulo}."
                )
    # Um sítio de risco pode aparecer no VCF com genótipo 0/0: o que importa é não haver nenhuma dosagem > 0.
    usados = {id(x) for fonte in fontes.values() for x in fonte.fontes}
    tios_sem_variante = [
        f for f in familiares if f.e_tio and id(f) in usados and not any(_dosagens_por_locus(f.anotadas).values())
    ]
    for f in tios_sem_variante:
        msgs.append(
            f"{f.rotulo}: nenhuma variante de risco encontrada. Um tio ou tia **não portador** não é usado como "
            "evidência: aproveitá-lo exigiria a frequência alélica populacional da variante para montar a priori "
            "dos avós, que não está disponível para variantes patogênicas raras de ELA."
        )
    return msgs


def tabela_limitacoes() -> pd.DataFrame:
    """O que a reconstrução por parentes sustenta e o que não sustenta."""
    return pd.DataFrame(
        [
            {
                "aspecto": "marginalização do genitor não observado",
                "situacao": "implementada e exata",
                "detalhe": "o descendente recebe um alelo de cada linhagem e nada mais no modelo depende do "
                "genótipo do genitor, então P(alelo) = E[dosagem do genitor]/2 é exata, não aproximação",
            },
            {
                "aspecto": "avô, avó, tio ou tia portador",
                "situacao": "implementado",
                "detalhe": "τ = (soma das dosagens das fontes / 2) × 1/2; tio portador implica avô portador "
                "obrigatório, o que dá o mesmo τ de um avô heterozigoto",
            },
            {
                "aspecto": "avô ou avó não enviado",
                "situacao": "tratado como não portador",
                "detalhe": "hipótese usual para variante rara e conservadora: não infla o risco estimado",
            },
            {
                "aspecto": "tio ou tia NÃO portador",
                "situacao": "não usado como evidência",
                "detalhe": "exigiria priori sobre o genótipo dos avós e, com ela, a frequência alélica "
                "populacional da variante, desconhecida ou ausente da base para variantes patogênicas raras",
            },
            {
                "aspecto": "verossimilhança completa de pedigree",
                "situacao": "não implementada (trabalho futuro)",
                "detalhe": "todos os parentes entrando como evidência simultânea (peeling de Elston-Stewart), "
                "em vez da regra de prioridade por linhagem usada aqui",
            },
            {
                "aspecto": "irmãos, primos, bisavós e consanguinidade",
                "situacao": "não modelados",
                "detalhe": "apenas genitores, avós e tios/tias de cada linhagem são aceitos",
            },
            {
                "aspecto": "variante de novo",
                "situacao": "não considerada",
                "detalhe": "supõe-se que a variante encontrada num parente foi herdada, e não surgiu de novo",
            },
        ]
    )
