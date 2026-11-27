"""Validação estatística do artefato sobre dados sintéticos com verdade conhecida.

Atende aos direcionamentos do orientador sobre avaliação do modelo preditivo: calibração (Brier Score e curva
de calibração), discriminação (C-index de Harrell e AUC dependente do tempo), erro de predição da idade de
início por gene, cobertura dos intervalos de 95 %, divergência entre as curvas F(t) estimadas e as teóricas, e
robustez a erros de identificação de variantes (falsos positivos e negativos) com análise de sensibilidade em
tornado.

Complementa — não substitui — `avaliacao.py`, que já cobre aderência teórica, estabilidade numérica, coerência
das curvas, tempo de processamento e sensibilidade a conjuntos de parâmetros.

Desenho do experimento
----------------------
Como não há coorte clínica, tudo é feito numa **coorte sintética de famílias com verdade conhecida**:

1. cada família recebe uma configuração de dosagens parentais (por padrão, os cinco cenários do TCC, seção 4.5,
   mais uma família sem variante de risco);
2. para o descendente, sorteia-se o genótipo pela CPT mendeliana, a manifestação com a penetrância **verdadeira**
   (o valor publicado, π*) e a idade de início pela distribuição G(t) do gene — isto é a *verdade*;
3. aplica-se censura à direita (idade da última avaliação), de modo que os estimadores precisem lidar com censura;
4. a **predição do modelo** para esse descendente é F_i(t) = 1 − ∏_g (1 − P(C_g) · π̂_g · G_g(t)), calculada apenas
   a partir das dosagens parentais, sem conhecer o genótipo sorteado — exatamente o que o artefato entrega na tela.

Depois comparam-se predição e verdade com estimadores próprios de dados de sobrevivência: a ponderação pelo
inverso da probabilidade de censura (IPCW, GRAF et al., 1999; UNO et al., 2007) entra em todas as métricas que
dependem de desfecho observado, e a curva de calibração usa Kaplan-Meier dentro de cada faixa de risco predito.

Três escolhas abaixo são **de desenho do experimento de validação**, não parâmetros biológicos, e estão
explicitadas como tal: a composição da coorte de famílias, a distribuição da idade de última avaliação (censura)
e o número de réplicas. Nenhum parâmetro epidemiológico novo foi inventado: penetrâncias, intervalos publicados,
curvas de início, efeito do sexo e limiares continuam vindo de `config/parametros_literatura.yaml`.

Referências dos estimadores
---------------------------
- HARRELL, F. E. et al. Evaluating the yield of medical tests. *JAMA*, v. 247, n. 18, p. 2543–2546, 1982.
- GRAF, E. et al. Assessment and comparison of prognostic classification schemes for survival data.
  *Statistics in Medicine*, v. 18, n. 17–18, p. 2529–2545, 1999. (Brier Score ponderado por IPCW)
- UNO, H. et al. Evaluating prediction rules for t-year survivors with censored regression models.
  *Journal of the American Statistical Association*, v. 102, n. 478, p. 527–537, 2007. (AUC cumulativa/dinâmica)
- AUSTIN, P. C.; HARRELL, F. E.; van KLAVEREN, D. Graphical calibration curves and the integrated calibration
  index (ICI) for survival models. *Statistics in Medicine*, v. 39, n. 21, p. 2714–2742, 2020.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from lifelines import KaplanMeierFitter
from lifelines.utils import concordance_index
from scipy import stats

from .calibracao import Parametros
from .exato import DistribuicaoInicio, prob_portador
from .sobrevivencia import QUALQUER

# ---------------------------------------------------------------------------
# Composição da coorte de validação (escolha de desenho do experimento)
# ---------------------------------------------------------------------------
# Cada entrada: (rótulo, {gene: (dosagem_mae, dosagem_pai)}). Os cinco primeiros são os cenários familiares do
# TCC (4.5); o sexto é o controle sem variante de risco, para que a coorte tenha indivíduos de risco nulo.
CONFIGURACOES_TCC: tuple[tuple[str, dict[str, tuple[int, int]]], ...] = (
    ("1 — pai het. SOD1", {"SOD1": (0, 1)}),
    ("2 — mãe com expansão C9orf72", {"C9orf72": (1, 0)}),
    ("3 — pai het. SOD1 × mãe C9orf72", {"SOD1": (0, 1), "C9orf72": (1, 0)}),
    ("4 — ambos het. SOD1 (recessiva)", {"SOD1": (1, 1)}),
    ("5 — pai het. TARDBP × mãe het. FUS", {"TARDBP": (0, 1), "FUS": (1, 0)}),
    ("6 — sem variante de risco", {}),
)
HERANCA_RECESSIVA_EM = {"4 — ambos het. SOD1 (recessiva)": {"SOD1": "recessiva"}}

# Idade da última avaliação sem sintomas (censura à direita). Escolha de desenho: uniforme na faixa adulta,
# para produzir censura informativa o bastante que os estimadores com IPCW precisem de fato corrigi-la.
CENSURA_PADRAO = (30.0, 90.0)


@dataclass
class CoorteValidacao:
    """Coorte sintética de famílias: verdade simulada + predição do modelo para cada descendente."""

    dados: pd.DataFrame  # uma linha por descendente
    curvas_preditas: dict[str, np.ndarray]  # rótulo da configuração -> F(t) predito na grade `t`
    t: np.ndarray
    por_gene: dict[str, np.ndarray] = field(default_factory=dict)  # gene -> idade verdadeira de início (NaN = sem)
    parametros: Parametros | None = None
    sexo: str | None = None
    horizonte: float = 90.0


def _heranca(par: Parametros, rotulo: str, gene: str) -> str:
    return HERANCA_RECESSIVA_EM.get(rotulo, {}).get(gene, par.genes[gene].heranca)


def _f_predita(par: Parametros, config: dict, rotulo: str, t: np.ndarray, sexo: str | None) -> np.ndarray:
    """F(t) que o artefato prediz para o descendente dessa família: 1 − ∏_g (1 − P(C_g)·π̂_g·G_g(t))."""
    f = np.zeros_like(t, dtype=float)
    um_menos = np.ones_like(t, dtype=float)
    for gene, (dm, df) in config.items():
        g = par.genes[gene]
        pc = prob_portador(dm, df, _heranca(par, rotulo, gene))
        um_menos = um_menos * (1 - pc * g.pen_media * g.distribuicao_sexo(sexo).cdf(t))
    return 1 - um_menos if config else f


def gerar_coorte(
    parametros: Parametros,
    n: int = 5_000,
    sexo: str | None = None,
    seed: int = 20261123,
    configuracoes=CONFIGURACOES_TCC,
    censura=CENSURA_PADRAO,
    horizonte: float | None = None,
    passo: float = 0.5,
) -> CoorteValidacao:
    """Simula `n` descendentes com verdade conhecida e anexa a predição do modelo para cada um.

    Verdade: genótipo pela CPT mendeliana, manifestação com a penetrância publicada π* e idade de início por G(t).
    Predição: F(t) a partir apenas das dosagens parentais, como o artefato faz na tela.
    """
    rng = np.random.default_rng(seed)
    horizonte = float(horizonte or parametros.horizonte_anos)
    t = np.arange(0, horizonte + passo, passo)
    rotulos = [r for r, _ in configuracoes]
    idx = rng.integers(0, len(configuracoes), size=n)

    curvas = {r: _f_predita(parametros, c, r, t, sexo) for r, c in configuracoes}
    genes_usados = sorted({g for _, c in configuracoes for g in c})
    inicio_por_gene = {g: np.full(n, np.nan) for g in genes_usados}

    inicio_verdadeiro = np.full(n, np.inf)
    gene_causal = np.array([""] * n, dtype=object)
    for k, (rotulo, config) in enumerate(configuracoes):
        sel = np.flatnonzero(idx == k)
        if not sel.size:
            continue
        for gene, (dm, df) in config.items():
            g = parametros.genes[gene]
            dist = g.distribuicao_sexo(sexo)
            m = sel.size
            dose = (rng.random(m) < dm / 2).astype(int) + (rng.random(m) < df / 2).astype(int)
            portador = dose == 2 if _heranca(parametros, rotulo, gene) == "recessiva" else dose >= 1
            # penetrância VERDADEIRA: o valor publicado (ponto), não um sorteio da prior
            manifesta = portador & (rng.random(m) < g.pen_valor)
            idades = np.full(m, np.nan)
            if manifesta.any():
                idades[manifesta] = dist.amostrar(rng, int(manifesta.sum()))
            inicio_por_gene[gene][sel] = idades
            onde = sel[manifesta]
            troca = idades[manifesta] < inicio_verdadeiro[onde]
            inicio_verdadeiro[onde[troca]] = idades[manifesta][troca]
            gene_causal[onde[troca]] = gene

    # censura à direita: idade da última avaliação sem sintomas, limitada pelo horizonte
    c = rng.uniform(censura[0], censura[1], size=n)
    c = np.minimum(c, horizonte)
    manifestou = np.isfinite(inicio_verdadeiro)
    tempo = np.where(manifestou & (inicio_verdadeiro <= c), inicio_verdadeiro, c)
    evento = manifestou & (inicio_verdadeiro <= c)

    dados = pd.DataFrame(
        {
            "configuracao": [rotulos[i] for i in idx],
            "tempo": tempo,
            "evento": evento,
            "inicio_verdadeiro": np.where(manifestou, inicio_verdadeiro, np.nan),
            "manifesta_verdadeiro": manifestou,
            "gene_causal": gene_causal,
            "idade_censura": c,
        }
    )
    # predição do modelo, pessoa a pessoa (depende só da configuração familiar)
    matriz = np.vstack([curvas[r] for r in rotulos])
    dados["risco_vitalicio_predito"] = matriz[idx, -1]
    return CoorteValidacao(
        dados=dados,
        curvas_preditas=curvas,
        t=t,
        por_gene=inicio_por_gene,
        parametros=parametros,
        sexo=sexo,
        horizonte=horizonte,
    )


def _f_predita_individual(coorte: CoorteValidacao, idades: np.ndarray) -> np.ndarray:
    """F_i(idade) para cada indivíduo, interpolado na grade das curvas preditas."""
    t = coorte.t
    saida = np.empty(len(coorte.dados))
    for rotulo, curva in coorte.curvas_preditas.items():
        sel = (coorte.dados.configuracao == rotulo).to_numpy()
        if sel.any():
            saida[sel] = np.interp(idades[sel] if idades.ndim else idades, t, curva)
    return saida


def _f_predita_em(coorte: CoorteValidacao, idade: float) -> np.ndarray:
    return _f_predita_individual(coorte, np.full(len(coorte.dados), float(idade)))


# ---------------------------------------------------------------------------
# IPCW: ponderação pelo inverso da probabilidade de não ter sido censurado
# ---------------------------------------------------------------------------
def _km_censura(tempo: np.ndarray, evento: np.ndarray):
    """Kaplan-Meier da distribuição de censura Ĝ(t) (troca o indicador de evento)."""
    km = KaplanMeierFitter().fit(tempo, event_observed=(~np.asarray(evento, bool)).astype(int))

    def g(x):
        v = km.survival_function_at_times(np.atleast_1d(np.asarray(x, float))).to_numpy()
        return np.clip(v, 1e-8, None)

    return g


def brier_ipcw(tempo, evento, risco_predito, tau: float) -> dict:
    """Brier Score em `tau` com censura tratada por IPCW (GRAF et al., 1999).

    `risco_predito` é a probabilidade predita de o evento ocorrer **até** `tau` (F̂(tau)).
    Devolve também o Brier do modelo nulo (predição constante = 1 − KM(tau)) e o escore de habilidade
    (IPA = 1 − BS/BS_nulo), que diz quanto o modelo melhora sobre não personalizar nada.
    """
    tempo = np.asarray(tempo, float)
    evento = np.asarray(evento, bool)
    risco = np.asarray(risco_predito, float)
    g = _km_censura(tempo, evento)
    g_tau = float(g(tau)[0])
    caso = (tempo <= tau) & evento  # evento observado antes de tau
    controle = tempo > tau  # sobreviveu a tau
    peso = np.zeros_like(tempo)
    peso[caso] = 1.0 / g(tempo[caso])
    peso[controle] = 1.0 / g_tau
    contrib = np.zeros_like(tempo)
    contrib[caso] = (1.0 - risco[caso]) ** 2
    contrib[controle] = risco[controle] ** 2
    bs = float(np.sum(peso * contrib) / len(tempo))

    km = KaplanMeierFitter().fit(tempo, event_observed=evento.astype(int))
    nulo = float(1 - km.survival_function_at_times([tau]).to_numpy()[0])
    contrib_n = np.zeros_like(tempo)
    contrib_n[caso] = (1.0 - nulo) ** 2
    contrib_n[controle] = nulo**2
    bs_nulo = float(np.sum(peso * contrib_n) / len(tempo))
    return {
        "tau": float(tau),
        "brier": bs,
        "brier_modelo_nulo": bs_nulo,
        "escore_de_habilidade_ipa": (1 - bs / bs_nulo) if bs_nulo > 0 else np.nan,
        "n": int(len(tempo)),
        "eventos_ate_tau": int(caso.sum()),
        "em_risco_apos_tau": int(controle.sum()),
        "risco_predito_medio": float(risco.mean()),
        "incidencia_km_em_tau": nulo,
    }


def auc_dependente_tempo(tempo, evento, risco_predito, tau: float) -> dict:
    """AUC cumulativa/dinâmica em `tau` com IPCW (UNO et al., 2007).

    Caso = evento observado até `tau`; controle = livre de evento após `tau`; empates no risco contam 0,5.
    """
    tempo = np.asarray(tempo, float)
    evento = np.asarray(evento, bool)
    risco = np.asarray(risco_predito, float)
    g = _km_censura(tempo, evento)
    caso = (tempo <= tau) & evento
    controle = tempo > tau
    if not caso.any() or not controle.any():
        return {"tau": float(tau), "auc": np.nan, "casos": int(caso.sum()), "controles": int(controle.sum())}
    w = 1.0 / g(tempo[caso])
    rc, rk = risco[caso][:, None], risco[controle][None, :]
    concordante = (rc > rk).astype(float) + 0.5 * (rc == rk)
    num = float(np.sum(w[:, None] * concordante))
    den = float(np.sum(w) * controle.sum())
    return {
        "tau": float(tau),
        "auc": num / den if den > 0 else np.nan,
        "casos": int(caso.sum()),
        "controles": int(controle.sum()),
    }


def c_index(tempo, evento, risco_predito) -> float:
    """C-index de Harrell: concordância entre risco predito e ordem dos tempos observados (maior risco → evento antes)."""
    return float(
        concordance_index(
            np.asarray(tempo, float), -np.asarray(risco_predito, float), np.asarray(evento, bool).astype(int)
        )
    )


# ---------------------------------------------------------------------------
# 1. Calibração (Brier Score e curva de calibração)
# ---------------------------------------------------------------------------
def _faixas_de_risco(risco: np.ndarray, n_faixas: int) -> list[np.ndarray]:
    """Índices de cada faixa da curva de calibração, em ordem crescente de risco predito.

    Quando o risco predito assume poucos valores distintos (na coorte de validação, um por configuração familiar),
    cada valor forma a sua própria faixa. Repartir valores empatados em faixas de mesmo tamanho deixaria a
    composição de cada faixa à mercê da ordem dada aos empates, que muda de uma máquina para outra, e com ela o erro
    de calibração publicado. Com muitos valores distintos, faixas de mesmo tamanho, com ordenação estável.
    """
    valores = np.unique(risco)
    if len(valores) <= 2 * n_faixas:
        return [np.flatnonzero(risco == v) for v in valores]
    return list(np.array_split(np.argsort(risco, kind="stable"), n_faixas))


def calibracao(coorte: CoorteValidacao, taus=(50.0, 60.0, 70.0, 90.0), n_faixas: int = 5) -> dict:
    """Brier Score por horizonte e curva de calibração (risco predito vs frequência observada por Kaplan-Meier).

    Calibração ≠ discriminação: aqui se pergunta se 20 % predito corresponde a 20 % observado, não se o modelo
    ordena corretamente quem adoece antes (isso é a seção de discriminação).

    As faixas da curva seguem `_faixas_de_risco`: na coorte de validação, uma por configuração familiar; `n_faixas`
    só vale quando o risco predito tem muitos valores distintos.
    """
    d = coorte.dados
    tempo, evento = d.tempo.to_numpy(), d.evento.to_numpy()
    configuracao = d.configuracao.to_numpy()
    linhas_bs, linhas_cal = [], []
    for tau in taus:
        risco = _f_predita_em(coorte, tau)
        linhas_bs.append(brier_ipcw(tempo, evento, risco, tau))
        # curva de calibração: faixas de risco predito; observado = 1 − KM(tau) dentro da faixa (trata censura)
        for i, gidx in enumerate(_faixas_de_risco(risco, n_faixas), start=1):
            if not len(gidx):
                continue
            km = KaplanMeierFitter().fit(tempo[gidx], event_observed=evento[gidx].astype(int))
            obs = float(1 - km.survival_function_at_times([tau]).to_numpy()[0])
            ci = km.confidence_interval_
            prox = ci.index[ci.index <= tau]
            lo, hi = ci.loc[prox[-1]].to_numpy() if len(prox) else (np.nan, np.nan)
            linhas_cal.append(
                {
                    "tau": float(tau),
                    "faixa": i,
                    "configuracoes": "; ".join(sorted(set(configuracao[gidx]))),
                    "n": int(len(gidx)),
                    "risco_predito_medio": float(risco[gidx].mean()),
                    "observado_km": obs,
                    "observado_ic95_inf": float(1 - hi) if np.isfinite(hi) else np.nan,
                    "observado_ic95_sup": float(1 - lo) if np.isfinite(lo) else np.nan,
                    "diferenca": obs - float(risco[gidx].mean()),
                }
            )
    cal = pd.DataFrame(linhas_cal)
    bs = pd.DataFrame(linhas_bs)
    # ICI: erro absoluto médio de calibração entre as faixas (AUSTIN; HARRELL; van KLAVEREN, 2020)
    resumo = (
        cal.assign(abs_dif=cal.diferenca.abs())
        .groupby("tau", as_index=False)
        .agg(erro_medio_calibracao=("abs_dif", "mean"), erro_max_calibracao=("abs_dif", "max"))
    )
    return {"brier": bs.merge(resumo, on="tau", how="left"), "curva_calibracao": cal}


# ---------------------------------------------------------------------------
# 2. Discriminação (C-index de Harrell e AUC dependente do tempo)
# ---------------------------------------------------------------------------
def discriminacao(coorte: CoorteValidacao, landmarks=(30.0, 40.0, 50.0), janelas=(10, 20)) -> dict:
    """C-index global e AUC dependente do tempo nas janelas de 10 e 20 anos a partir de cada idade de referência.

    A AUC de 10 e 20 anos é calculada em desenho de *landmark*: entre os descendentes ainda sem evento na idade
    de referência a₀, o risco predito é o risco condicional do artefato em a₀ + janela, e o desfecho é ter ou não
    manifestado nessa janela — com a censura corrigida por IPCW. Medir a AUC em t = 10 ou 20 anos de idade seria
    degenerado: a ELA praticamente não se manifesta antes dos 30 anos e não haveria casos.
    """
    d = coorte.dados
    tempo, evento = d.tempo.to_numpy(), d.evento.to_numpy()
    risco_vit = d.risco_vitalicio_predito.to_numpy()
    global_ = {
        "metrica": "C-index de Harrell (coorte completa, escore = risco vitalício predito)",
        "valor": c_index(tempo, evento, risco_vit),
        "n": int(len(d)),
        "eventos": int(evento.sum()),
    }
    linhas = []
    for a0 in landmarks:
        vivos = tempo > a0
        if vivos.sum() < 50:
            continue
        t_l, e_l = tempo[vivos] - a0, evento[vivos]
        f_a0 = _f_predita_em(coorte, a0)[vivos]
        linhas.append(
            {
                "idade_referencia": a0,
                "janela_anos": np.nan,
                "metrica": "C-index de Harrell (landmark)",
                "valor": c_index(t_l, e_l, risco_vit[vivos]),
                "n": int(vivos.sum()),
                "eventos": int(e_l.sum()),
            }
        )
        for w in janelas:
            f_tau = _f_predita_em(coorte, a0 + w)[vivos]
            risco_cond = np.clip((f_tau - f_a0) / np.clip(1 - f_a0, 1e-12, None), 0, 1)
            a = auc_dependente_tempo(t_l, e_l, risco_cond, float(w))
            linhas.append(
                {
                    "idade_referencia": a0,
                    "janela_anos": w,
                    "metrica": f"AUC dependente do tempo ({w} anos, IPCW)",
                    "valor": a["auc"],
                    "n": int(vivos.sum()),
                    "eventos": a["casos"],
                }
            )
            b = brier_ipcw(t_l, e_l, risco_cond, float(w))
            linhas.append(
                {
                    "idade_referencia": a0,
                    "janela_anos": w,
                    "metrica": f"Brier Score ({w} anos, IPCW)",
                    "valor": b["brier"],
                    "n": int(vivos.sum()),
                    "eventos": b["eventos_ate_tau"],
                }
            )
    return {"global": pd.DataFrame([global_]), "por_landmark": pd.DataFrame(linhas)}


# ---------------------------------------------------------------------------
# 3. Erro de predição da idade de início, por gene
# ---------------------------------------------------------------------------
def erro_idade_inicio(coorte: CoorteValidacao) -> pd.DataFrame:
    """Erro absoluto médio (MAE) entre a idade de início predita pelo modelo e a verdadeira, por gene.

    Predição do modelo para quem manifesta por causa do gene g: a mediana de G_g(t) (o ponto que o artefato
    publica na Tabela 3). Verdade: a idade sorteada na simulação.

    Quem **não manifesta** (os "curados" do modelo de cura mista) e quem foi **censurado antes do início** não
    recebem idade predita nem entram no MAE — atribuir-lhes uma idade fictícia inventaria um desfecho que não
    existe. As duas contagens ficam em colunas próprias, para que a exclusão seja auditável.
    """
    d = coorte.dados
    par = coorte.parametros
    linhas = []
    for gene, idades in coorte.por_gene.items():
        g = par.genes[gene]
        dist = g.distribuicao_sexo(coorte.sexo)
        predito = float(dist.mediana)
        # Por gene: quem manifesta ESSE gene e cujo início ocorreu antes da última avaliação. Não se usa aqui o
        # "gene causal" (o de início mais precoce), que selecionaria só os inícios precoces de cada gene.
        censura = d.idade_censura.to_numpy()
        manifestou = np.isfinite(idades)
        observado = manifestou & (idades <= censura)
        censurado_antes = manifestou & (idades > censura)
        em_risco = int(_familias_com(coorte, gene).sum())  # descendentes de famílias em que o gene aparece
        if observado.sum() == 0:
            linhas.append({"gene": gene, "n_avaliados": 0, "mae_anos": np.nan})
            continue
        verdade = idades[observado]
        erro = np.abs(verdade - predito)
        # Sem a seleção por censura: todos os que realmente manifestam, inclusive os cujo início cairia depois
        # da última avaliação. Isola o erro do modelo do viés que a censura introduz ao cortar os inícios tardios.
        todos = idades[manifestou]
        erro_todos = np.abs(todos - predito)
        # Terceira leitura: MAE ponderado por IPCW sobre os inícios OBSERVADOS. Cada início em t entra com peso
        # 1/Ĝ(t), o inverso da probabilidade de ainda não ter sido censurado àquela idade, de modo que os
        # inícios tardios — justamente os que a censura corta — recuperam o peso que teriam numa coorte sem
        # censura. Ao contrário da coluna "sem seleção por censura", que só existe porque a verdade é
        # sintética, esta é calculável em dados reais: a concordância entre as duas é que mostra se a correção
        # de censura funciona neste desenho.
        g_cens = _km_censura(d.tempo.to_numpy(), d.evento.to_numpy())
        peso = 1.0 / g_cens(verdade)
        mae_ipcw = float(np.sum(peso * erro) / np.sum(peso))
        vies_ipcw = float(np.sum(peso * (predito - verdade)) / np.sum(peso))
        linhas.append(
            {
                "gene": gene,
                "idade_predita_anos": round(predito, 2),
                "idade_verdadeira_media_anos": round(float(verdade.mean()), 2),
                "idade_verdadeira_mediana_anos": round(float(np.median(verdade)), 2),
                "mae_anos": round(float(erro.mean()), 2),
                "erro_mediano_anos": round(float(np.median(erro)), 2),
                "vies_anos": round(float((predito - verdade).mean()), 2),
                "rmse_anos": round(float(np.sqrt(np.mean((verdade - predito) ** 2))), 2),
                "mae_anos_ipcw": round(mae_ipcw, 2),
                "vies_anos_ipcw": round(vies_ipcw, 2),
                "mae_anos_sem_selecao_por_censura": round(float(erro_todos.mean()), 2),
                "vies_anos_sem_selecao_por_censura": round(float((predito - todos).mean()), 2),
                "n_todos_que_manifestam": int(manifestou.sum()),
                "n_avaliados": int(observado.sum()),
                "n_em_risco_no_gene": em_risco,
                "n_nao_manifestam_excluidos": int((~manifestou & _familias_com(coorte, gene)).sum()),
                "n_censurados_antes_do_inicio_excluidos": int(censurado_antes.sum()),
                "tratamento_dos_excluidos": "sem idade predita e fora do MAE (não se atribui idade de início fictícia)",
            }
        )
    return pd.DataFrame(linhas)


def _familias_com(coorte: CoorteValidacao, gene: str) -> np.ndarray:
    rotulos = {r for r, c in CONFIGURACOES_TCC if gene in c}
    return coorte.dados.configuracao.isin(rotulos).to_numpy()


# ---------------------------------------------------------------------------
# 4. Cobertura dos intervalos de 95 %
# ---------------------------------------------------------------------------
def cobertura_intervalos(
    parametros: Parametros,
    configuracao: dict[str, tuple[int, int]] | None = None,
    rotulo: str = "3 — pai het. SOD1 × mãe C9orf72",
    repeticoes: int = 2_000,
    n: int = 10_000,
    sexo: str | None = None,
    seed: int = 4242,
    passo: float = 1.0,
    ns_banda=(1_000, 10_000, 100_000),
) -> dict:
    """Cobertura observada dos intervalos de 95 %, separando dois objetos distintos (que o relatório não deve misturar):

    (a) **intervalo de credibilidade do parâmetro** (risco vitalício): a cada réplica sorteia-se a penetrância
        verdadeira π* da própria prior Beta publicada e verifica-se se ela cai dentro da banda de 95 % que o
        artefato publica. É a verificação de calibração da propagação bayesiana: deve dar ≈ 95 %.
    (b) **banda de credibilidade da curva F(t)**: mesma ideia, ponto a ponto no tempo — a banda de F(t) é uma
        faixa pontual, não uma banda simultânea, então cobre ≈ 95 % *em cada t*, e não 95 % da curva inteira.
    (c) **intervalo amostral de Monte Carlo**: com π fixo, verifica se o valor exato cai no IC 95 % binomial da
        estimativa de Monte Carlo. Mede o amostrador, não a incerteza do parâmetro.
    """
    config = configuracao or dict(CONFIGURACOES_TCC[2][1])
    rng = np.random.default_rng(seed)
    horizonte = parametros.horizonte_anos
    t = np.arange(0, horizonte + passo, passo)

    genes = list(config)
    pc = np.array([prob_portador(*config[g], _heranca(parametros, rotulo, g)) for g in genes])
    alphas = np.array([parametros.genes[g].alpha for g in genes])
    betas = np.array([parametros.genes[g].beta for g in genes])
    gt = np.vstack([parametros.genes[g].distribuicao_sexo(sexo).cdf(t) for g in genes])  # (G, T)

    # banda publicada pelo artefato: percentis dos sorteios da prior (mesmo cálculo de resumo_combinado)
    sorteios = rng.beta(alphas, betas, size=(n, len(genes)))
    risco_sorteios = 1 - np.prod(1 - pc[None, :] * sorteios, axis=1)
    banda_param = (float(np.percentile(risco_sorteios, 2.5)), float(np.percentile(risco_sorteios, 97.5)))
    f_sorteios = 1 - np.prod(1 - (pc[None, :, None] * sorteios[:, :, None]) * gt[None, :, :], axis=1)  # (n, T)
    banda_f = np.percentile(f_sorteios, [2.5, 97.5], axis=0)

    # (a) e (b): verdades sorteadas da prior
    pis = rng.beta(alphas, betas, size=(repeticoes, len(genes)))
    risco_verdadeiro = 1 - np.prod(1 - pc[None, :] * pis, axis=1)
    dentro_param = (risco_verdadeiro >= banda_param[0]) & (risco_verdadeiro <= banda_param[1])
    f_verdadeiro = 1 - np.prod(1 - (pc[None, :, None] * pis[:, :, None]) * gt[None, :, :], axis=1)  # (R, T)
    dentro_f = (f_verdadeiro >= banda_f[0][None, :]) & (f_verdadeiro <= banda_f[1][None, :])
    # só faz sentido avaliar onde a banda tem largura (F(t) = 0 para t pequeno em todas as curvas)
    tem_largura = (banda_f[1] - banda_f[0]) > 1e-9

    # (c) intervalo amostral de Monte Carlo, com π fixo no valor publicado
    pi_fixo = np.array([parametros.genes[g].pen_valor for g in genes])
    p_exato = float(1 - np.prod(1 - pc * pi_fixo))
    m = 2_000
    dentro_mc = []
    for _ in range(repeticoes):
        manifesta = np.zeros(m, dtype=bool)
        for j, g in enumerate(genes):
            dm, df = config[g]
            dose = (rng.random(m) < dm / 2).astype(int) + (rng.random(m) < df / 2).astype(int)
            portador = dose == 2 if _heranca(parametros, rotulo, g) == "recessiva" else dose >= 1
            manifesta |= portador & (rng.random(m) < pi_fixo[j])
        p = manifesta.mean()
        ep = np.sqrt(max(p * (1 - p), 1e-12) / m)
        dentro_mc.append(abs(p - p_exato) <= 1.959964 * ep)

    resumo = pd.DataFrame(
        [
            {
                "objeto": "intervalo de credibilidade do risco vitalício (parâmetro)",
                "nominal": 0.95,
                "cobertura_observada": float(dentro_param.mean()),
                "replicas": repeticoes,
                "ep_mc_da_cobertura": float(np.sqrt(0.95 * 0.05 / repeticoes)),
                "limites": f"{banda_param[0]:.4f}–{banda_param[1]:.4f}",
            },
            {
                "objeto": "banda de 95 % da curva F(t) (pontual, média sobre t)",
                "nominal": 0.95,
                "cobertura_observada": float(dentro_f[:, tem_largura].mean()),
                "replicas": repeticoes,
                "ep_mc_da_cobertura": float(np.sqrt(0.95 * 0.05 / repeticoes)),
                "limites": "pontual por t; ver tabela de cobertura por idade",
            },
            {
                "objeto": "intervalo amostral de Monte Carlo de P(manifesta) (π fixo)",
                "nominal": 0.95,
                "cobertura_observada": float(np.mean(dentro_mc)),
                "replicas": repeticoes,
                "ep_mc_da_cobertura": float(np.sqrt(0.95 * 0.05 / repeticoes)),
                "limites": f"binomial em torno de p̂, N = {m}",
            },
        ]
    )
    resumo["diagnostico"] = [_diagnostico_cobertura(c, repeticoes) for c in resumo.cobertura_observada]
    por_idade = pd.DataFrame(
        {
            "idade": t[tem_largura],
            "cobertura_pontual": dentro_f[:, tem_largura].mean(axis=0),
            "largura_da_banda": (banda_f[1] - banda_f[0])[tem_largura],
        }
    )

    # A banda publicada é estimada por percentis de N sorteios da prior, então ela própria tem erro de Monte
    # Carlo. Com N na casa das centenas os percentis 2,5 e 97,5 ficam imprecisos e a cobertura cai abaixo de 95 %;
    # a partir de 1.000 sorteios a perda é menor que o erro de Monte Carlo da própria cobertura. Esta tabela mostra
    # a cobertura obtida com cada N; o critério para escolher o N das execuções continua sendo a estabilidade
    # (Tabela 5).
    linhas_n = []
    for n_b in ns_banda:
        s = rng.beta(alphas, betas, size=(n_b, len(genes)))
        r = 1 - np.prod(1 - pc[None, :] * s, axis=1)
        lo, hi = np.percentile(r, [2.5, 97.5])
        dentro = (risco_verdadeiro >= lo) & (risco_verdadeiro <= hi)
        linhas_n.append(
            {
                "n_sorteios_da_banda": n_b,
                "limite_inferior": round(float(lo), 4),
                "limite_superior": round(float(hi), 4),
                "cobertura_observada": round(float(dentro.mean()), 4),
                "replicas": repeticoes,
                "diagnostico": _diagnostico_cobertura(float(dentro.mean()), repeticoes),
            }
        )
    return {
        "resumo": resumo,
        "cobertura_por_idade": por_idade,
        "cobertura_por_n": pd.DataFrame(linhas_n),
        "banda_f": banda_f,
        "t": t,
    }


def _diagnostico_cobertura(c: float, r: int) -> str:
    ep = float(np.sqrt(0.95 * 0.05 / r))
    if c < 0.95 - 2 * ep:
        return "subcobertura (abaixo do nominal além de 2 erros padrão)"
    if c > 0.95 + 2 * ep:
        return "cobertura excessiva (acima do nominal além de 2 erros padrão)"
    return "compatível com 95 % (dentro de 2 erros padrão)"


# ---------------------------------------------------------------------------
# 5. Divergência entre as curvas estimadas e as teóricas
# ---------------------------------------------------------------------------
def divergencia_curvas(coorte: CoorteValidacao) -> pd.DataFrame:
    """Distância entre a F(t) estimada na coorte (Kaplan-Meier) e a F(t) teórica usada para gerar os dados.

    Duas métricas, nos mesmos instantes e nas mesmas condições de simulação:

    - **Kolmogorov–Smirnov**: sup_t |F_estimada(t) − F_teórica(t)|, a maior distância vertical entre as curvas.
      Está na mesma unidade do risco: 0,01 = um ponto percentual de discrepância máxima. Como F(t) é uma
      sub-distribuição (o platô é o risco vitalício, não 1), este é o supremo da diferença, não o teste de KS.
    - **Wasserstein-1** sobre a distribuição *condicional* da idade de início G(t), que é uma distribuição
      própria: a área entre as curvas acumuladas, em anos. 1,0 = em média um ano de deslocamento.

    Ainda se reporta o teste de aderência de Kolmogorov–Smirnov de uma amostra (as idades simuladas contra G
    teórica), que dá um valor-p, e o L1 entre as F(t) (área entre curvas, em pontos de risco × anos).
    """
    d = coorte.dados
    t = coorte.t
    linhas = []
    for rotulo, teorica in coorte.curvas_preditas.items():
        sel = (d.configuracao == rotulo).to_numpy()
        if sel.sum() < 30 or teorica.max() <= 0:
            continue
        km = KaplanMeierFitter().fit(d.tempo.to_numpy()[sel], event_observed=d.evento.to_numpy()[sel].astype(int))
        estimada = 1 - km.survival_function_at_times(t).to_numpy()
        dif = np.abs(estimada - teorica)
        linhas.append(
            {
                "unidade": rotulo,
                "n": int(sel.sum()),
                "eventos": int(d.evento.to_numpy()[sel].sum()),
                "ks_sup_dif_F": round(float(dif.max()), 4),
                "idade_do_sup": round(float(t[int(np.argmax(dif))]), 1),
                "l1_area_entre_F": round(float(np.trapezoid(dif, t)), 3),
                "F_teorico_no_horizonte": round(float(teorica[-1]), 4),
                "F_estimado_no_horizonte": round(float(estimada[-1]), 4),
            }
        )
    # Wasserstein-1 e teste de aderência sobre a idade de início, por gene (distribuição própria)
    for gene, idades in coorte.por_gene.items():
        obs = idades[np.isfinite(idades)]
        if obs.size < 30:
            continue
        dist = coorte.parametros.genes[gene].distribuicao_sexo(coorte.sexo)
        teo = dist.ppf(np.linspace(0.0005, 0.9995, 20_000))
        ks = stats.ks_1samp(obs, lambda x: dist.cdf(x))
        linhas.append(
            {
                "unidade": f"idade de início — {gene}",
                "n": int(obs.size),
                "eventos": int(obs.size),
                "ks_sup_dif_F": round(float(ks.statistic), 4),
                "valor_p_ks": round(float(ks.pvalue), 4),
                "wasserstein_anos": round(float(stats.wasserstein_distance(obs, teo)), 3),
                "mediana_simulada": round(float(np.median(obs)), 2),
                "mediana_teorica": round(float(dist.mediana), 2),
            }
        )
    return pd.DataFrame(linhas)


# ---------------------------------------------------------------------------
# 6. Robustez a erros de identificação de variantes e tornado
# ---------------------------------------------------------------------------
def robustez_entrada(
    parametros: Parametros,
    configuracao: dict[str, tuple[int, int]] | None = None,
    rotulo: str = "3 — pai het. SOD1 × mãe C9orf72",
    taxas_fn=(0.0, 0.05, 0.10, 0.20),
    taxas_fp=(0.0, 0.05, 0.10, 0.20),
    repeticoes: int = 300,
    sexo: str | None = None,
    seed: int = 909,
) -> pd.DataFrame:
    """Sensibilidade do risco estimado a erros na identificação das variantes nos VCFs.

    O erro é injetado no **vetor de dosagens**, que é exatamente a saída da etapa de identificação de variantes
    (camada 1) e a entrada do núcleo estocástico (camada 2):

    - **falso negativo** (taxa `fn`): uma variante de risco realmente presente não é identificada — a dosagem
      daquele genitor cai para 0;
    - **falso positivo** (taxa `fp`): uma variante de risco que não existe é atribuída a um genitor — entra um
      lócus heterozigoto espúrio, sorteado entre os genes-alvo ausentes da família.

    São erros **simulados** para medir a sensibilidade do artefato, e não erros observados em arquivos de
    pacientes: nenhuma conclusão aqui diz respeito à qualidade de um VCF real.
    """
    config = dict(configuracao or CONFIGURACOES_TCC[2][1])
    rng = np.random.default_rng(seed)
    outros = [g for g in parametros.genes if g not in config]

    def risco(cfg: dict) -> float:
        um = 1.0
        for gene, (dm, df) in cfg.items():
            if dm + df == 0:
                continue
            g = parametros.genes[gene]
            um *= 1 - prob_portador(dm, df, _heranca(parametros, rotulo, gene)) * g.pen_media
        return 1 - um

    base = risco(config)
    linhas = []
    for fn in taxas_fn:
        for fp in taxas_fp:
            amostras = np.empty(repeticoes)
            n_fn = n_fp = 0
            for r in range(repeticoes):
                cfg = {g: list(v) for g, v in config.items()}
                for gene, dos in cfg.items():
                    for lado in (0, 1):
                        if dos[lado] > 0 and rng.random() < fn:
                            dos[lado] = 0
                            n_fn += 1
                if outros and rng.random() < fp:
                    gene = outros[int(rng.integers(len(outros)))]
                    lado = int(rng.integers(2))
                    novo = [0, 0]
                    novo[lado] = 1
                    cfg[gene] = novo
                    n_fp += 1
                amostras[r] = risco({g: tuple(v) for g, v in cfg.items()})
            linhas.append(
                {
                    "taxa_falso_negativo": fn,
                    "taxa_falso_positivo": fp,
                    "risco_vitalicio_sem_erro": round(base, 4),
                    "risco_vitalicio_medio": round(float(amostras.mean()), 4),
                    "desvio_padrao": round(float(amostras.std(ddof=1)), 4),
                    "variacao_absoluta": round(float(amostras.mean() - base), 4),
                    "variacao_relativa": round(float((amostras.mean() - base) / base), 4) if base else np.nan,
                    "p05": round(float(np.percentile(amostras, 5)), 4),
                    "p95": round(float(np.percentile(amostras, 95)), 4),
                    "erros_fn_injetados": n_fn,
                    "erros_fp_injetados": n_fp,
                    "repeticoes": repeticoes,
                }
            )
    return pd.DataFrame(linhas)


def tornado(
    parametros: Parametros,
    configuracao: dict[str, tuple[int, int]] | None = None,
    rotulo: str = "3 — pai het. SOD1 × mãe C9orf72",
    sexo: str | None = "F",
) -> pd.DataFrame:
    """Análise de sensibilidade em tornado: quanto o risco vitalício combinado se move quando cada parâmetro vai
    de um extremo ao outro da **faixa publicada** para ele.

    Nenhuma variação arbitrária do tipo ±10 % é usada. As faixas vêm de onde o parâmetro já está documentado em
    `config/parametros_literatura.yaml`, com citação:

    - penetrância de cada gene: limites inferior e superior do IC 95 % publicado (DOUGLAS; BARALLE, 2024);
    - conjunto alternativo de penetrâncias do exemplo do orientador e penetrância de coorte familiar do C9orf72
      (MURPHY et al., 2017), ambos já registrados em `sensibilidade:` no YAML;
    - efeito do sexo na idade de início (GOUTMAN et al., 2022), nos dois extremos documentados.

    O efeito sobre a idade mediana de início aparece numa coluna à parte, porque a penetrância não a desloca.
    """
    config = dict(configuracao or CONFIGURACOES_TCC[2][1])
    genes = [g for g, (dm, df) in config.items() if dm + df > 0]
    pc = {g: prob_portador(*config[g], _heranca(parametros, rotulo, g)) for g in genes}

    def risco(pen: dict[str, float]) -> float:
        return 1 - float(np.prod([1 - pc[g] * pen[g] for g in genes]))

    base_pen = {g: parametros.genes[g].pen_media for g in genes}
    base = risco(base_pen)
    linhas = []

    for g in genes:
        lo, hi = parametros.genes[g].pen_ic95
        r_lo, r_hi = risco({**base_pen, g: lo}), risco({**base_pen, g: hi})
        linhas.append(
            {
                "parametro": f"penetrância de {g}",
                "valor_base": round(base_pen[g], 3),
                "extremo_inferior": round(lo, 3),
                "extremo_superior": round(hi, 3),
                "risco_no_inferior": round(r_lo, 4),
                "risco_no_superior": round(r_hi, 4),
                "amplitude": round(abs(r_hi - r_lo), 4),
                "fonte_da_faixa": parametros.genes[g].pen_citacao[:120],
            }
        )

    ex = parametros.sensibilidade.get("exemplo_professor", {}).get("genes", {})
    if ex and all(g in ex for g in genes):
        alt = {g: float(ex[g]["penetrancia"]) for g in genes}
        linhas.append(
            {
                "parametro": "conjunto de penetrâncias (literatura × exemplo do orientador)",
                "valor_base": "literatura",
                "extremo_inferior": "literatura",
                "extremo_superior": "exemplo do orientador",
                "risco_no_inferior": round(base, 4),
                "risco_no_superior": round(risco(alt), 4),
                "amplitude": round(abs(risco(alt) - base), 4),
                "fonte_da_faixa": parametros.sensibilidade["exemplo_professor"].get("descricao", "")[:120],
            }
        )
    fam = parametros.sensibilidade.get("C9orf72_coorte_familiar", {})
    if fam and "C9orf72" in genes:
        alt = {**base_pen, "C9orf72": float(fam["penetrancia"])}
        linhas.append(
            {
                "parametro": "penetrância do C9orf72 (populacional × coorte familiar)",
                "valor_base": round(base_pen["C9orf72"], 3),
                "extremo_inferior": round(base_pen["C9orf72"], 3),
                "extremo_superior": float(fam["penetrancia"]),
                "risco_no_inferior": round(base, 4),
                "risco_no_superior": round(risco(alt), 4),
                "amplitude": round(abs(risco(alt) - base), 4),
                "fonte_da_faixa": fam.get("citacao", "")[:120],
            }
        )

    # Efeito do sexo: documentado só para o C9orf72 (GOUTMAN et al., 2022). Não altera o risco vitalício —
    # desloca a idade de início —, então entra com amplitude 0 em risco e amplitude própria em anos.
    for g in genes:
        pg = parametros.genes[g]
        m, f = pg.distribuicao_sexo("M").mediana, pg.distribuicao_sexo("F").mediana
        if abs(m - f) < 1e-9:
            continue
        linhas.append(
            {
                "parametro": f"sexo do descendente ({g})",
                "valor_base": sexo or "não informado",
                "extremo_inferior": "M",
                "extremo_superior": "F",
                "risco_no_inferior": round(base, 4),
                "risco_no_superior": round(base, 4),
                "amplitude": 0.0,
                "amplitude_idade_mediana_anos": round(abs(m - f), 2),
                "fonte_da_faixa": pg.delta_citacao[:120],
            }
        )

    df = pd.DataFrame(linhas).sort_values("amplitude", ascending=False).reset_index(drop=True)
    if "amplitude_idade_mediana_anos" not in df:
        df["amplitude_idade_mediana_anos"] = 0.0
    df["amplitude_idade_mediana_anos"] = df["amplitude_idade_mediana_anos"].fillna(0.0)
    df.insert(0, "risco_base", round(base, 4))
    return df


# ---------------------------------------------------------------------------
# Orquestração
# ---------------------------------------------------------------------------
def validar(
    parametros: Parametros,
    n: int = 20_000,
    sexo: str | None = "F",
    seed: int = 20261123,
    repeticoes_cobertura: int = 500,
    repeticoes_robustez: int = 300,
    taus=(50.0, 60.0, 70.0, 90.0),
) -> dict:
    """Roda todas as avaliações e devolve as tabelas prontas para o relatório."""
    coorte = gerar_coorte(parametros, n=n, sexo=sexo, seed=seed)
    cal = calibracao(coorte, taus=taus)
    disc = discriminacao(coorte)
    return {
        "coorte": coorte,
        "brier": cal["brier"],
        "curva_calibracao": cal["curva_calibracao"],
        "discriminacao_global": disc["global"],
        "discriminacao_landmark": disc["por_landmark"],
        "erro_idade": erro_idade_inicio(coorte),
        "cobertura": cobertura_intervalos(parametros, repeticoes=repeticoes_cobertura, sexo=sexo, seed=seed + 1),
        "divergencia": divergencia_curvas(coorte),
        "robustez": robustez_entrada(parametros, repeticoes=repeticoes_robustez, sexo=sexo, seed=seed + 2),
        "tornado": tornado(parametros, sexo=sexo),
    }


# ---------------------------------------------------------------------------
# Figuras da validação (ficam neste módulo para manter a funcionalidade nova isolada)
# ---------------------------------------------------------------------------
def figura_calibracao(curva: pd.DataFrame, caminho, tau: float | None = None) -> dict:
    """Curva de calibração: risco predito médio por faixa vs frequência observada (Kaplan-Meier), com IC 95 %."""
    import matplotlib.pyplot as plt

    from .relatorio import _salvar, preparar_estilo

    preparar_estilo()
    taus = [tau] if tau is not None else sorted(curva.tau.unique())
    fig, eixos = plt.subplots(1, len(taus), figsize=(4.6 * len(taus), 4.3), squeeze=False)
    for ax, tt in zip(eixos[0], taus):
        c = curva[curva.tau == tt].sort_values("risco_predito_medio")
        lim = float(max(c.risco_predito_medio.max(), c.observado_km.max())) * 1.15 + 0.01
        ax.plot([0, lim], [0, lim], color="0.6", ls="--", lw=1, label="calibração perfeita")
        erro = np.vstack(
            [
                (c.observado_km - c.observado_ic95_inf).clip(lower=0).to_numpy(),
                (c.observado_ic95_sup - c.observado_km).clip(lower=0).to_numpy(),
            ]
        )
        ax.errorbar(
            c.risco_predito_medio,
            c.observado_km,
            yerr=erro,
            fmt="o-",
            color="#1f77b4",
            capsize=3,
            lw=1.6,
            ms=6,
            label="faixas de risco predito (IC 95 % de Kaplan-Meier)",
        )
        ax.set_xlim(0, lim)
        ax.set_ylim(0, lim)
        ax.set_xlabel("risco predito pelo modelo")
        ax.set_ylabel("frequência observada na coorte sintética")
        ax.set_title(f"horizonte de {tt:.0f} anos")
        ax.legend(fontsize=8, loc="upper left")
    fig.tight_layout()
    return _salvar(
        fig,
        caminho,
        "Figura V1 — Curva de calibração: risco predito vs frequência observada (Kaplan-Meier) por faixa de risco",
    )


def figura_tornado(tornado_df: pd.DataFrame, caminho) -> dict:
    """Tornado: amplitude do risco vitalício combinado quando cada parâmetro percorre sua faixa publicada."""
    import matplotlib.pyplot as plt

    from .relatorio import _salvar, preparar_estilo

    preparar_estilo()
    d = tornado_df[tornado_df.amplitude > 0].sort_values("amplitude")
    base = float(tornado_df.risco_base.iloc[0])
    fig, ax = plt.subplots(figsize=(8.2, 0.75 * max(len(d), 2) + 1.6))
    y = np.arange(len(d))
    baixo = np.minimum(d.risco_no_inferior, d.risco_no_superior).to_numpy()
    alto = np.maximum(d.risco_no_inferior, d.risco_no_superior).to_numpy()
    ax.barh(y, alto - baixo, left=baixo, color="#1f77b4", alpha=0.85, height=0.6)
    ax.axvline(base, color="#d62728", lw=1.6, label=f"risco com os parâmetros adotados ({base:.1%})")
    for i, (lo, hi) in enumerate(zip(baixo, alto)):
        ax.text(lo - 0.005, i, f"{lo:.1%}", va="center", ha="right", fontsize=8)
        ax.text(hi + 0.005, i, f"{hi:.1%}", va="center", ha="left", fontsize=8)
    ax.set_yticks(y)
    ax.set_yticklabels(d.parametro)
    ax.set_xlabel("risco vitalício combinado de manifestação")
    ax.set_xlim(max(0.0, baixo.min() - 0.08), min(1.0, alto.max() + 0.08))
    ax.set_ylim(-1.0, len(d) - 0.4)
    ax.legend(fontsize=9, loc="lower right", framealpha=0.95)
    fig.tight_layout()
    return _salvar(
        fig,
        caminho,
        "Figura V2 — Análise de sensibilidade em tornado: efeito de cada parâmetro, dentro da faixa publicada, "
        "sobre o risco vitalício combinado",
    )


def figura_robustez(robustez_df: pd.DataFrame, caminho) -> dict:
    """Variação relativa do risco estimado por taxa de falso negativo, uma linha por taxa de falso positivo."""
    import matplotlib.pyplot as plt

    from .relatorio import CORES, _salvar, preparar_estilo

    preparar_estilo()
    fig, ax = plt.subplots(figsize=(7.4, 4.6))
    for i, (fp, g) in enumerate(robustez_df.groupby("taxa_falso_positivo")):
        g = g.sort_values("taxa_falso_negativo")
        ax.plot(
            g.taxa_falso_negativo,
            100 * g.variacao_relativa,
            "o-",
            color=CORES[i % len(CORES)],
            label=f"falso positivo {fp:.0%}",
            lw=1.8,
            ms=5,
        )
    ax.axhline(0, color="0.5", lw=1, ls="--")
    ax.set_xlabel("taxa de falso negativo na identificação das variantes")
    ax.set_ylabel("variação do risco vitalício estimado (%)")
    ax.legend(fontsize=9, title="erro de entrada simulado", title_fontsize=9)
    fig.tight_layout()
    return _salvar(
        fig,
        caminho,
        "Figura V3 — Robustez a erros simulados de identificação de variantes: variação do risco estimado por "
        "taxa de falso negativo e de falso positivo",
    )


def figura_cobertura(cob: dict, caminho) -> dict:
    """Cobertura pontual da banda de 95 % de F(t) ao longo da idade, com a largura da banda no eixo secundário."""
    import matplotlib.pyplot as plt

    from .relatorio import _salvar, preparar_estilo

    preparar_estilo()
    d = cob["cobertura_por_idade"]
    fig, ax = plt.subplots(figsize=(7.4, 4.4))
    ax.plot(d.idade, 100 * d.cobertura_pontual, color="#1f77b4", lw=1.8, label="cobertura observada")
    ax.axhline(95, color="#d62728", ls="--", lw=1.4, label="nominal: 95 %")
    ax.set_xlabel("idade (anos)")
    ax.set_ylabel("cobertura pontual da banda de 95 % (%)")
    ax.set_ylim(80, 100)
    ax2 = ax.twinx()
    ax2.plot(d.idade, d.largura_da_banda, color="0.55", lw=1.2, ls=":", label="largura da banda")
    ax2.set_ylabel("largura da banda de F(t)")
    ax2.grid(False)
    linhas = ax.get_lines() + ax2.get_lines()
    ax.legend(linhas, [l.get_label() for l in linhas], fontsize=9, loc="lower left")
    fig.tight_layout()
    return _salvar(
        fig,
        caminho,
        "Figura V4 — Cobertura pontual observada da banda de credibilidade de 95 % de F(t), por idade",
    )


def figura_divergencia(coorte: CoorteValidacao, caminho) -> dict:
    """F(t) teórica (parâmetros da simulação) vs estimada por Kaplan-Meier na coorte sintética."""
    import matplotlib.pyplot as plt
    from lifelines import KaplanMeierFitter as _KM

    from .relatorio import CORES, _salvar, preparar_estilo

    preparar_estilo()
    d, t = coorte.dados, coorte.t
    uteis = [(r, c) for r, c in coorte.curvas_preditas.items() if c.max() > 0]
    fig, ax = plt.subplots(figsize=(7.8, 4.8))
    for i, (rotulo, teorica) in enumerate(uteis):
        sel = (d.configuracao == rotulo).to_numpy()
        km = _KM().fit(d.tempo.to_numpy()[sel], event_observed=d.evento.to_numpy()[sel].astype(int))
        est = 1 - km.survival_function_at_times(t).to_numpy()
        cor = CORES[i % len(CORES)]
        ax.plot(t, teorica, color=cor, lw=1.9, label=f"{rotulo} — teórica")
        ax.plot(t, est, color=cor, lw=1.3, ls="--", alpha=0.85, label=f"{rotulo} — Kaplan-Meier")
    ax.set_xlabel("idade (anos)")
    ax.set_ylabel("risco acumulado F(t)")
    ax.legend(fontsize=7.5, ncol=2, loc="lower right", framealpha=0.95)
    fig.tight_layout()
    return _salvar(
        fig,
        caminho,
        "Figura V5 — Divergência entre as curvas F(t) teóricas e as estimadas por Kaplan-Meier na coorte sintética",
    )
