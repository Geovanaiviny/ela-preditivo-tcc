"""Modelo de riscos proporcionais de Cox como abordagem **comparativa** ao modelo de cura mista.

Direcionamento do orientador: ajustar um `CoxPHFitter` na coorte sintética e comparar seus resultados com os do
modelo de cura mista já implementado em `sobrevivencia.py`. O Cox entra como termo de comparação — o modelo de
cura mista continua sendo o do artefato, e nada aqui o substitui.

O que já existia e é reaproveitado
----------------------------------
- `monte_carlo.simular_numpy` / `rede_bayesiana.simular_pymc` geram a coorte: `n` fecundações hipotéticas com
  dose, status de portador, manifestação e idade de início por lócus.
- `sobrevivencia.coorte_sintetica` transforma isso em (duração, evento) com censura no horizonte — é daí que
  saem o tempo de acompanhamento e o indicador de evento usados no Cox.
- `sobrevivencia.MisturaCuraWeibullFitter` é o ajustador de cura mista com que o Cox é comparado.

O que faltava e este módulo acrescenta
--------------------------------------
A coorte do artefato é organizada por *unidade* (um lócus ou o combinado), sem covariáveis — o modelo de cura
mista é univariado e não precisa delas. Um modelo de regressão precisa de uma linha por indivíduo com as
covariáveis ao lado: é o que `coorte_regressao` monta, usando a **dosagem alélica 0/1/2 do descendente** por
lócus, que é a mesma representação que o artefato já usa na camada 1 (`genotipo.vetor_dosagem`).

Diferença conceitual entre os dois modelos (o ponto da comparação)
------------------------------------------------------------------
O modelo de cura mista supõe que uma fração 1 − π **nunca** manifesta: S(∞) = 1 − P(C)·π > 0, que é exatamente
a penetrância incompleta do aconselhamento genético. O Cox não tem fração de cura: ele modela a razão de riscos
instantâneos e supõe que ela é **constante no tempo**. Sob penetrância incompleta essa razão não é constante —
entre portadores o risco instantâneo sobe na faixa de início e depois cai, enquanto entre não portadores
permanece nulo —, então a hipótese de riscos proporcionais tende a falhar. Por isso a comparação só é
apresentada junto do teste da hipótese (resíduos de Schoenfeld) e nunca como conclusiva por si.
"""

from __future__ import annotations

import warnings

import numpy as np
import pandas as pd
from lifelines import CoxPHFitter, KaplanMeierFitter
from lifelines.statistics import proportional_hazard_test

from . import sobrevivencia
from .monte_carlo import ResultadoSimulacao


def _nome_covariavel(rotulo: str) -> str:
    """Rótulo do lócus → nome de coluna utilizável numa fórmula de regressão."""
    limpo = "".join(ch if ch.isalnum() else "_" for ch in rotulo)
    while "__" in limpo:
        limpo = limpo.replace("__", "_")
    return f"dose_{limpo.strip('_')}"


def coorte_regressao(res: ResultadoSimulacao, horizonte: float = 90.0) -> pd.DataFrame:
    """Uma linha por descendente simulado, com tempo até o evento, indicador de evento e covariáveis.

    - `duracao`: idade do primeiro início se houve manifestação até o horizonte; senão o horizonte (censura à
      direita), a mesma convenção de `sobrevivencia.coorte_sintetica`.
    - `evento`: manifestou algum lócus até o horizonte.
    - `dose_<lócus>`: dosagem alélica 0/1/2 do descendente naquele lócus (covariável).
    - `portador_<lócus>`: indicador de portador segundo a herança do lócus (covariável alternativa).
    """
    manifesta = res.manifesta_qualquer & (np.nan_to_num(res.idade_qualquer, nan=np.inf) <= horizonte)
    dados = {
        "duracao": np.where(manifesta, res.idade_qualquer, horizonte),
        "evento": manifesta.astype(int),
    }
    for j, l in enumerate(res.loci):
        nome = _nome_covariavel(l.rotulo)
        dados[nome] = res.dose[:, j].astype(int)
        dados[nome.replace("dose_", "portador_")] = res.portador[:, j].astype(int)
    df = pd.DataFrame(dados)
    df.attrs["loci"] = [l.rotulo for l in res.loci]
    df.attrs["covariaveis_dose"] = [_nome_covariavel(l.rotulo) for l in res.loci]
    df.attrs["covariaveis_portador"] = [_nome_covariavel(l.rotulo).replace("dose_", "portador_") for l in res.loci]
    df.attrs["sexo"] = res.sexo
    df.attrs["horizonte"] = float(horizonte)
    return df


def ajustar_cox(coorte: pd.DataFrame, covariaveis: list[str] | None = None, penalizador: float = 0.0) -> CoxPHFitter:
    """Ajusta o `CoxPHFitter` da Lifelines na coorte de regressão.

    Covariáveis padrão: a dosagem alélica de cada lócus. Covariáveis sem variação na coorte (dosagem constante)
    são removidas, porque o Cox não as identifica.
    """
    covariaveis = list(covariaveis or coorte.attrs.get("covariaveis_dose", []))
    uteis = [c for c in covariaveis if coorte[c].nunique() > 1]
    if not uteis:
        raise ValueError(
            "nenhuma covariável com variação na coorte: sem variação de dosagem o Cox não é identificável "
            "(acontece quando todos os descendentes simulados têm o mesmo genótipo)"
        )
    cph = CoxPHFitter(penalizer=penalizador)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        cph.fit(coorte[["duracao", "evento", *uteis]], duration_col="duracao", event_col="evento")
    cph.covariaveis_ = uteis
    return cph


def tabela_coeficientes(cph: CoxPHFitter) -> pd.DataFrame:
    """Coeficientes do Cox: log-razão de riscos, razão de riscos (HR) e IC 95 %, por covariável."""
    s = cph.summary
    return pd.DataFrame(
        {
            "covariavel": s.index,
            "coeficiente_log_hr": s["coef"].round(4).to_numpy(),
            "erro_padrao": s["se(coef)"].round(4).to_numpy(),
            "razao_de_riscos_hr": s["exp(coef)"].round(4).to_numpy(),
            "hr_ic95_inf": s["exp(coef) lower 95%"].round(4).to_numpy(),
            "hr_ic95_sup": s["exp(coef) upper 95%"].round(4).to_numpy(),
            "estatistica_z": s["z"].round(3).to_numpy(),
            "valor_p": s["p"].to_numpy(),
            "interpretacao": [
                f"cada cópia a mais do alelo de risco multiplica o risco instantâneo por {hr:.2f}"
                for hr in s["exp(coef)"]
            ],
        }
    )


def testar_riscos_proporcionais(cph: CoxPHFitter, coorte: pd.DataFrame) -> pd.DataFrame:
    """Teste de riscos proporcionais pelos resíduos de Schoenfeld escalonados, por covariável e global.

    Valor-p baixo = a razão de riscos muda ao longo do tempo e a hipótese central do Cox não se sustenta.
    """
    cols = ["duracao", "evento", *cph.covariaveis_]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        r = proportional_hazard_test(cph, coorte[cols], time_transform="rank")
    s = r.summary
    linhas = [
        {
            "covariavel": idx if isinstance(idx, str) else " / ".join(str(x) for x in idx),
            "estatistica_qui2": round(float(linha["test_statistic"]), 3),
            "graus_de_liberdade": int(linha.get("degrees_of_freedom", 1)),
            "valor_p": float(linha["p"]),
            "hipotese_de_riscos_proporcionais": "rejeitada (p < 0,05)" if linha["p"] < 0.05 else "não rejeitada",
        }
        for idx, linha in s.iterrows()
    ]
    df = pd.DataFrame(linhas)
    df.attrs["alguma_rejeitada"] = bool((df.valor_p < 0.05).any())
    return df


# ---------------------------------------------------------------------------
# Comparação com o modelo de cura mista
# ---------------------------------------------------------------------------
def comparar(
    res: ResultadoSimulacao,
    horizonte: float = 90.0,
    passo: float = 1.0,
) -> dict:
    """Compara, por estrato genotípico, as curvas de sobrevivência do Cox, do modelo de cura mista e do
    Kaplan-Meier, contra a curva teórica que gerou os dados.

    Estratos: as combinações de dosagem do descendente efetivamente observadas na coorte. Em cada estrato:

    - **verdade**: S(t) = 1 − ∏_g (1 − 1[portador_g] · π_g · G_g(t)), montada com os mesmos parâmetros usados
      na simulação (o estrato fixa o genótipo, então P(C) vira 0 ou 1);
    - **Kaplan-Meier**: estimador não paramétrico, referência empírica;
    - **cura mista**: `sobrevivencia.MisturaCuraWeibullFitter` ajustado dentro do estrato;
    - **Cox**: S(t) predita pelo `CoxPHFitter` para o perfil de covariáveis do estrato.

    Devolve a tabela por estrato, a tabela de coeficientes, o teste de riscos proporcionais e as curvas.
    """
    coorte = coorte_regressao(res, horizonte)
    cph = ajustar_cox(coorte)
    ph = testar_riscos_proporcionais(cph, coorte)
    t = np.arange(0, horizonte + passo, passo)
    doses = cph.covariaveis_

    estratos, curvas = [], []
    for chave, g in coorte.groupby(doses, sort=True):
        chave = chave if isinstance(chave, tuple) else (chave,)
        if len(g) < 30:
            continue
        rotulo = ", ".join(f"{c.replace('dose_', '')}={v}" for c, v in zip(doses, chave))

        # verdade analítica do estrato
        s_verdade = np.ones_like(t, dtype=float)
        for j, l in enumerate(res.loci):
            nome = _nome_covariavel(l.rotulo)
            d = chave[doses.index(nome)] if nome in doses else int(coorte[nome].iloc[0])
            portador = (d == 2) if l.recessivo else (d >= 1)
            if portador:
                s_verdade *= 1 - l.pen_media * l.dist.cdf(t)

        km = KaplanMeierFitter().fit(g.duracao.values, event_observed=g.evento.values)
        s_km = km.survival_function_at_times(t).to_numpy()

        mc = sobrevivencia.ajustar_mistura_cura(
            pd.DataFrame({"duracao": g.duracao.values, "evento": g.evento.values.astype(bool)})
        )
        s_cura = mc.survival_function_at_times(t).to_numpy() if mc is not None else np.full_like(t, np.nan)

        perfil = pd.DataFrame([dict(zip(doses, chave))])
        s_cox = cph.predict_survival_function(perfil, times=t).iloc[:, 0].to_numpy()

        curvas.append(
            pd.DataFrame(
                {
                    "estrato": rotulo,
                    "t": t,
                    "S_verdade": s_verdade,
                    "S_km": s_km,
                    "S_cura_mista": s_cura,
                    "S_cox": s_cox,
                }
            )
        )
        estratos.append(
            {
                "estrato": rotulo,
                "n": int(len(g)),
                "eventos": int(g.evento.sum()),
                "fracao_sem_evento_no_horizonte": round(float(s_km[-1]), 4),
                "S_inf_verdadeiro": round(float(s_verdade[-1]), 4),
                "S_inf_cura_mista": round(float(s_cura[-1]), 4) if np.isfinite(s_cura[-1]) else np.nan,
                "S_inf_cox": round(float(s_cox[-1]), 4),
                "pi_cura_mista": round(float(mc.pi_), 4) if mc is not None else np.nan,
                "erro_max_cura_mista": (
                    round(float(np.max(np.abs(s_cura - s_verdade))), 4) if np.isfinite(s_cura).all() else np.nan
                ),
                "erro_max_cox": round(float(np.max(np.abs(s_cox - s_verdade))), 4),
                "erro_max_km": round(float(np.max(np.abs(s_km - s_verdade))), 4),
            }
        )
    if not estratos:
        raise ValueError("nenhum estrato genotípico com pelo menos 30 descendentes na coorte simulada")

    tabela = pd.DataFrame(estratos)
    # Estrato sem nenhum evento não permite ajustar o modelo de cura mista (precisa de ≥ 10 eventos): fica
    # registrado como não ajustado, e não como vitória do Cox.
    tabela["modelo_mais_proximo_da_verdade"] = np.select(
        [
            tabela.erro_max_cura_mista.isna(),
            tabela.erro_max_cox < tabela.erro_max_cura_mista,
        ],
        ["cura mista não ajustada (sem eventos suficientes no estrato)", "Cox"],
        default="cura mista",
    )
    resumo = {
        "concordancia_cox": round(float(cph.concordance_index_), 4),
        "log_verossimilhanca_parcial_cox": round(float(cph.log_likelihood_), 2),
        "aic_parcial_cox": round(float(cph.AIC_partial_), 2),
        "n": int(len(coorte)),
        "eventos": int(coorte.evento.sum()),
        "riscos_proporcionais_rejeitados": bool(ph.attrs["alguma_rejeitada"]),
        "erro_max_medio_cura_mista": round(float(tabela.erro_max_cura_mista.mean(skipna=True)), 4),
        "erro_max_medio_cox": round(float(tabela.erro_max_cox.mean()), 4),
        "estratos_em_que_a_cura_mista_fica_mais_perto": int(
            (tabela.modelo_mais_proximo_da_verdade == "cura mista").sum()
        ),
        "estratos": int(len(tabela)),
    }
    return {
        "coorte": coorte,
        "cox": cph,
        "coeficientes": tabela_coeficientes(cph),
        "riscos_proporcionais": ph,
        "por_estrato": tabela,
        "curvas": pd.concat(curvas, ignore_index=True),
        "resumo": pd.DataFrame([resumo]),
    }


def diferencas_entre_abordagens(comparacao: dict) -> pd.DataFrame:
    """Quadro objetivo das diferenças entre as duas abordagens, com o que cada uma entrega e o que pressupõe."""
    ph_rejeitado = bool(comparacao["resumo"].riscos_proporcionais_rejeitados.iloc[0])
    return pd.DataFrame(
        [
            {
                "aspecto": "o que estima",
                "modelo_de_cura_mista (artefato)": "risco absoluto F(t) = P(C)·π·G(t), com fração que nunca manifesta",
                "cox (comparação)": "razão de riscos instantâneos entre perfis genotípicos; risco absoluto só via risco de base",
            },
            {
                "aspecto": "penetrância incompleta",
                "modelo_de_cura_mista (artefato)": "é parâmetro explícito (π), com prior Beta calibrada ao IC publicado",
                "cox (comparação)": "não existe no modelo; o platô aparece só como consequência da censura observada",
            },
            {
                "aspecto": "pressuposto central",
                "modelo_de_cura_mista (artefato)": "forma Weibull para a idade de início entre quem manifesta",
                "cox (comparação)": "riscos proporcionais: a razão de riscos é constante no tempo",
            },
            {
                "aspecto": "o pressuposto se sustenta nesta coorte?",
                "modelo_de_cura_mista (artefato)": "sim por construção (a simulação usa Weibull)",
                "cox (comparação)": (
                    "não: o teste de Schoenfeld rejeita riscos proporcionais"
                    if ph_rejeitado
                    else "o teste de Schoenfeld não rejeita riscos proporcionais nesta coorte"
                ),
            },
            {
                "aspecto": "incerteza do parâmetro epidemiológico",
                "modelo_de_cura_mista (artefato)": "propagada da literatura até a banda de 95 % de F(t)",
                "cox (comparação)": "só o erro amostral da coorte; não há de onde propagar a incerteza publicada",
            },
            {
                "aspecto": "uso no aconselhamento",
                "modelo_de_cura_mista (artefato)": "responde “qual a chance de manifestar e quando”, que é a pergunta do TCC",
                "cox (comparação)": "responde “quanto o risco instantâneo muda por cópia do alelo”, útil como leitura comparativa",
            },
        ]
    )


def figura_comparacao(curvas: pd.DataFrame, caminho) -> dict:
    """S(t) por estrato genotípico: curva teórica, Kaplan-Meier, modelo de cura mista e Cox."""
    import matplotlib.pyplot as plt

    from .relatorio import _salvar, preparar_estilo

    preparar_estilo()
    estratos = list(dict.fromkeys(curvas.estrato))
    n = len(estratos)
    cols = min(2, n)
    linhas = int(np.ceil(n / cols))
    fig, eixos = plt.subplots(linhas, cols, figsize=(6.0 * cols, 4.1 * linhas), squeeze=False, sharey=True)
    for ax, est in zip(eixos.ravel(), estratos):
        c = curvas[curvas.estrato == est]
        ax.plot(c.t, c.S_verdade, color="#111111", lw=2.2, label="verdade (parâmetros da simulação)")
        ax.plot(c.t, c.S_km, color="#7f7f7f", lw=1.3, ls=":", label="Kaplan-Meier (empírico)")
        if c.S_cura_mista.notna().any():
            ax.plot(c.t, c.S_cura_mista, color="#1f77b4", lw=1.8, ls="--", label="cura mista (artefato)")
        ax.plot(c.t, c.S_cox, color="#d62728", lw=1.8, ls="-.", label="Cox (comparação)")
        ax.set_title(est.replace("_", " "), fontsize=9)
        ax.set_xlabel("idade (anos)")
        ax.set_ylim(0, 1.02)
    eixos.ravel()[0].set_ylabel("S(t): probabilidade de permanecer assintomático")
    for ax in eixos.ravel()[n:]:
        ax.set_visible(False)
    eixos.ravel()[0].legend(fontsize=8, loc="lower left")
    fig.tight_layout()
    return _salvar(
        fig,
        caminho,
        "Figura C1 — Sobrevivência livre de sintomas por estrato genotípico: curva teórica, Kaplan-Meier, modelo "
        "de cura mista do artefato e modelo de Cox",
    )
