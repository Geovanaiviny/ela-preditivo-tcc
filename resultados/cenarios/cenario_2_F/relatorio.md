# Relatório do artefato — Cenário 2 (F): Mãe com expansão de hexanucleotídeos no C9orf72 (45 repetições, laudo) × pai selvagem

> AVISO: instrumento experimental de apoio à decisão no aconselhamento genético preditivo da ELA, construído com dados sintéticos e parâmetros populacionais da literatura. Não constitui diagnóstico, não substitui o julgamento clínico e não deve ser usado isoladamente em decisões sobre pacientes.

## Entrada

VCF materno: `cenario_2_mae.vcf` (amostra MAE); VCF paterno: `cenario_2_pai.vcf` (amostra PAI); laudo do C9orf72: mae: 45 repetições; sexo do descendente: F; idade atual sem sintomas: 30.0; motor: pymc; N = 10.000; seed = 42; horizonte = 90 anos.

## Qualidade dos dados (TCC 4.2.3)

- Mãe: montagem GRCh38 (coerente); 4/6 registros aprovados (67%); 1 aprovados encontrados na base de anotação (25%; estado de revisão 2★: 1); classes {'nao_anotada': 3, 'benigna': 1}; significado incerto: 0 (0% das anotadas); classificação conflitante: 0 (0%); risco com frequência > 1%: 0.
- Pai: montagem GRCh38 (coerente); 4/6 registros aprovados (67%); 1 aprovados encontrados na base de anotação (25%; estado de revisão 2★: 1); classes {'nao_anotada': 3, 'benigna': 1}; significado incerto: 0 (0% das anotadas); classificação conflitante: 0 (0%); risco com frequência > 1%: 0.
- Base de anotação: clinvar_base_consolidada; regra de classe: só Pathogenic/Likely pathogenic sustentam risco; significado incerto e classificações conflitantes não (TCC 4.2.2). Classificação conflitante só sustenta risco pela regra qualificada: mais da metade das classificações contadas na abertura do conflito é patogênica ou provavelmente patogênica e o fenótipo de ELA declara o modo de herança.

## Transmissão do C9orf72 por número de repetições

Alelos do laudo — mãe: 45 repetições (expandida (patogênica)); não dimensionado (normal); pai: não dimensionado (normal); não dimensionado (normal). A transmissão é modelada alelo a alelo, com o número de repetições conservado, e reproduz exatamente a P(portador) da representação por dosagem (diferença 0e+00); o ganho é descritivo. Antecipação desligada no YAML (`genes.C9orf72.antecipacao.ativo: false`): a idade de início não é deslocada. A Tabela 13 explica por que o parâmetro vem desligado. A idade de início não é modelada como função do número de repetições: a literatura é contraditória e a medida no sangue não prediz o início (Tabela 13).

## Resultado

- **C9orf72 expansão GGGGCC** (dominante; dosagens mãe/pai 1/0): P(portador) = 50.0% (MC 50.4%); penetrância média 33.3% [20.5%–47.5%]; risco vitalício 16.6% [10.2%–23.7%]; idade mediana de início 59.3 anos (p10–p90 MC: 45–71).
- **Combinado (qualquer lócus, independência)**: P(portador de ≥ 1) = 50.0%; risco vitalício 16.6% [10.3%–23.7%]; idade mediana do primeiro início 59.1 anos. Condicionando ao descendente assintomático aos 30 anos (rejeição de 12 sorteios), P(portador de ≥ 1 lócus) passa de 50.4% para 50.4% e o risco vitalício residual é 16.7%.

## Verificações

Aderência: maior desvio entre Monte Carlo e valor exato = 0.44 erros padrão (limite usual: 4). Coerência: risco vitalício por Kaplan-Meier = C9orf72 expansão GGGGCC: 16.8%, qualquer lócus: 16.8%. Recuperação Lifelines: erro relativo máximo em π = 0.1%. Tempo: 3.5 s no total (pymc: 1.80 s; motor cruzado: 0.00 s).

## Delimitação da personalização

- A personalização vem exclusivamente dos dados individuais informados: as variantes de risco identificadas nos VCFs dos dois genitores, o laudo de repetições do C9orf72 e os dados cadastrais do descendente (sexo e idade atual). Nada além disso entra no cálculo.
- Genótipo dos pais não é histórico familiar. O artefato usa o genótipo dos dois genitores, que é informação genética da família, mas NÃO usa histórico familiar de doença — quem adoeceu, com que idade, em quantas gerações. Esses dados não são coletados nem participam de nenhum cálculo.
- Ancestralidade NÃO é avaliada. O artefato não infere nem utiliza ancestralidade genética. As penetrâncias e as curvas de idade de início vêm de coortes europeias e norte-americanas e são aplicadas igualmente a qualquer pessoa, sem ajuste populacional; não há coortes brasileiras entre as fontes.
- Os lóci são combinados sob hipótese de independência entre genes, 1 − ∏(1 − P_g). Oligogenia, epistasia, fatores modificadores, mosaicismo, variantes de novo e faseamento não são modelados.
- A coorte da camada de sobrevivência é sintética, gerada pelo próprio Monte Carlo a partir dos parâmetros da literatura; não são dados clínicos observados.
- Em resumo: o resultado é personalizado no sentido de ser específico do casal e do descendente informados — não no sentido de incorporar o perfil familiar e ancestral completo do indivíduo.

## Limitações desta execução

Parâmetros provisórios (confirmar: true) em: C9orf72, TARDBP. Independência entre lóci; sem fatores modificadores; penetrância populacional de coortes europeias/norte-americanas; dados sintéticos.

## Tabelas

**Tabela 1 — Variantes aprovadas no filtro de qualidade e sua anotação, por genitor**

| amostra | gene | cromossomo | posicao | ref | alt | id | tipo | dosagem | repeticoes | classe | clnsig | estrelas | nome_curto | heranca | fonte_anotacao | regra_qualificada | nota_regra |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| MAE | TARDBP | 1 | 11020000 | G | A |  | snv | 0 |  | nao_anotada |  |  |  |  |  |  |  |
| MAE | TARDBP | 1 | 11020000 | G | T |  | snv | 1 |  | nao_anotada |  |  |  |  |  |  |  |
| MAE | FUS | 16 | 31185000 | A | G |  | snv | 1 |  | nao_anotada |  |  |  |  |  |  |  |
| MAE | SOD1 | 21 | 31659509 | G | T | rs17883296 | snv | 1 |  | benigna | Likely benign | 2 | rs17883296 |  | clinvar_base_consolidada:posicao_alelos | não |  |
| PAI | TARDBP | 1 | 11020000 | G | A |  | snv | 0 |  | nao_anotada |  |  |  |  |  |  |  |
| PAI | TARDBP | 1 | 11020000 | G | T |  | snv | 1 |  | nao_anotada |  |  |  |  |  |  |  |
| PAI | FUS | 16 | 31185000 | A | G |  | snv | 1 |  | nao_anotada |  |  |  |  |  |  |  |
| PAI | SOD1 | 21 | 31659509 | G | T | rs17883296 | snv | 1 |  | benigna | Likely benign | 2 | rs17883296 |  | clinvar_base_consolidada:posicao_alelos | não |  |

*Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*

Registros lidos/aprovados: mãe 6/4, pai 6/4. Reprovações: mãe {'fora_das_regioes': 1, 'filtro_nao_pass': 1, 'dp_baixo': 1, 'gq_baixo': 1}, pai {'fora_das_regioes': 1, 'filtro_nao_pass': 1, 'dp_baixo': 1, 'gq_baixo': 1}. Base de anotação: clinvar_base_consolidada (1458 variantes do ClinVar + 1 da tabela curada).


**Tabela 1b — Vetor genotípico parental: dosagem alélica (0/1/2) por lócus de risco e P(portador) exata; lócus com genótipo não determinado num genitor fica marcado como descartado e não entra no cálculo (TCC 4.3)**

| gene | variante | rs | tipo | heranca | dosagem_mae | dosagem_pai | repeticoes_mae | repeticoes_pai | clnsig | estrelas | fonte | p_portador_exato | descartado | observacao |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| C9orf72 | expansão GGGGCC |  | repeticao | dominante | 1 | 0 | 45 |  | Pathogenic | 1 | laudo | 0.5 | não |  |

*Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*


**Tabela 11 — Alelos GGGGCC do C9orf72 informados no laudo, por genitor: número de repetições e classe pelo limiar de expansão**

| genitor | alelo | repeticoes | classe | conta_como_risco | origem |
|---|---|---|---|---|---|
| mãe | 1 | 45 | expandida (patogênica) | sim | laudo laboratorial |
| mãe | 2 |  | não dimensionada | não | laudo laboratorial |
| pai | 1 |  | não dimensionada | não | sem laudo informado |
| pai | 2 |  | não dimensionada | não | sem laudo informado |

*Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*

Limiar patogênico: 30 repetições; faixa intermediária a partir de 24. Alelo não dimensionado é o segundo alelo quando o laudo informa apenas o maior: sabe-se que não é expandido, e nenhuma contagem lhe é atribuída.


**Tabela 12 — Transmissão do C9orf72 alelo a alelo: genótipos possíveis do descendente em número de repetições, com suas probabilidades**

| alelo_materno | alelo_paterno | repeticoes_materno | repeticoes_paterno | alelos_expandidos | alelos_intermediarios | portador | maior_alelo | probabilidade |
|---|---|---|---|---|---|---|---|---|
| 45 repetições (expandida (patogênica)) | não dimensionado (normal) | 45 |  | 1 | 0 | sim | 45 | 0.5 |
| não dimensionado (normal) | não dimensionado (normal) |  |  | 0 | 0 | não |  | 0.5 |

*Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*

P(portador de ≥ 1 alelo expandido) alelo a alelo = 0.5000, idêntica à fórmula de dosagem usada pelo artefato (0.5000; diferença 0.00e+00). A representação por repetições é mais informativa — acompanha alelos intermediários, que a dosagem descarta —, não um resultado diferente.


**Tabela 13 — Modelagem do C9orf72 por repetições: o que os dados disponíveis sustentam e o que não sustentam (número de repetições, limiar de expansão, idade de início, instabilidade e antecipação)**

| aspecto | situacao | o_que_o_artefato_faz | limitacao |
|---|---|---|---|
| número de repetições | disponível pelo laudo laboratorial | classifica cada alelo pelo limiar e transmite alelo a alelo, conservando a contagem | um VCF de variantes curtas não dimensiona a expansão (TCC 4.2.1); sem laudo não há contagem e o lócus só entra se o caminho secundário de VCF de repetições trouxer a informação |
| limiar de expansão | patogênico a partir de 30 repetições; faixa intermediária de 24 a 29 | classifica o alelo e só conta como risco o que está na faixa patogênica | expansões intermediárias (24–30) estão associadas à ELA (IACOANGELI et al., 2019), mas não há penetrância publicada para essa faixa: o alelo intermediário é informado, nunca convertido em risco |
| idade de início em função do tamanho da repetição | não modelada | G(t) do C9orf72 continua função do gene, não do número de repetições | a literatura é contraditória e, no conjunto, não sustenta a relação; a medida no sangue não serve como preditor do início (FOURNIER et al., 2019), e a instabilidade somática faz o tamanho no sangue divergir do tecido neural |
| instabilidade intergeracional | não modelada quantitativamente | supõe o número de repetições estável na transmissão e declara a hipótese | há relatos qualitativos de expansão na transmissão, mas não uma distribuição publicada do incremento por transmissão em C9orf72; para relaxar a hipótese seria preciso uma coorte com dimensionamento do repeat em pares pai-filho |
| antecipação | parâmetro disponível e DESLIGADO (5.4 ano(s) por geração no YAML) | quando ativo, desloca G(t) do C9orf72 para idades menores; desligado, nada muda | a evidência clínica é de uma coorte (VAN MOSSEVELDE et al., 2017) e os próprios autores registram que viés de recordação e fatores de geração podem superestimar a antecipação; os pares pai-filho com portador confirmado eram poucos demais para conclusão firme. Por isso o parâmetro vem desligado por padrão e marcado para confirmação |

*Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*


**Tabela 2 — Aderência teórica: probabilidades exatas vs Monte Carlo (PyMC e NumPy), erro padrão e qui-quadrado do genótipo do descendente**

| variante | n | p_portador_exato | p_portador_pymc | p_portador_numpy | ep_portador | desvio_portador_pymc_em_ep | desvio_portador_numpy_em_ep | p_manifesta_exato | p_manifesta_pymc | p_manifesta_numpy | ep_manifesta | desvio_manifesta_pymc_em_ep | desvio_manifesta_numpy_em_ep | qui2_genotipo_pymc | valor_p_genotipo_pymc | qui2_genotipo_numpy | valor_p_genotipo_numpy | idade_mediana_exata | idade_mediana_pymc | idade_mediana_numpy |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| C9orf72 expansão GGGGCC | 10000 | 0.5 | 0.5042 | 0.5015 | 0.005 | 0.84 | 0.3 | 0.1664 | 0.168 | 0.1675 | 0.0037 | 0.4397 | 0.3063 | 0.7056 | 0.4009 | 0.09 | 0.7642 | 59.3045 | 59.0751 | 59.3939 |
| qualquer lócus | 10000 | 0.5 | 0.5042 | 0.5015 |  |  |  | 0.1664 | 0.168 | 0.1675 | 0.0037 | 0.4397 | 0.3063 |  |  |  |  |  | 59.0751 | 59.3939 |

*Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*


**Tabela 3 — Probabilidade de transmissão (portador), penetrância e risco vitalício de manifestação por lócus e combinado, com intervalo de credibilidade de 95% (incerteza da penetrância) e idade de início**

| gene | variante | heranca | dosagem_mae | dosagem_pai | p_portador_exato | p_portador_mc | penetrancia_media | penetrancia_q025 | penetrancia_q975 | p_manifesta_exato | p_manifesta_mc | p_manifesta_q025 | p_manifesta_q975 | idade_mediana_exata | idade_mediana_mc | idade_p10_mc | idade_p90_mc |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| C9orf72 | C9orf72 expansão GGGGCC | dominante | 1 | 0 | 0.5 | 0.5042 | 0.3327 | 0.2048 | 0.4746 | 0.1664 | 0.168 | 0.1024 | 0.2373 | 59.3045 | 59.0751 | 44.6875 | 70.6903 |
| — | qualquer lócus | independência |  |  | 0.5 | 0.5042 |  |  |  | 0.1664 | 0.168 | 0.103 | 0.2368 |  | 59.0751 |  |  |

*Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*


**Tabela 4 — Risco condicional à idade atual sem sintomas: P(portador | assintomático), risco nos próximos 10 e 20 anos e risco vitalício residual, com banda de 95%**

| unidade | idade_atual | p_portador_condicional | risco_10_anos | risco_10_anos_q025 | risco_10_anos_q975 | risco_20_anos | risco_20_anos_q025 | risco_20_anos_q975 | risco_vitalicio | risco_vitalicio_q025 | risco_vitalicio_q975 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| C9orf72 expansão GGGGCC | 0 | 0.5 | 3.29e-07 | 2.04e-07 | 4.68e-07 | 5.42e-05 | 3.36e-05 | 7.72e-05 | 0.1664 | 0.103 | 0.2368 |
| C9orf72 expansão GGGGCC | 20 | 0.5 | 0.0009 | 0.0006 | 0.0013 | 0.0072 | 0.0044 | 0.0102 | 0.1663 | 0.103 | 0.2367 |
| C9orf72 expansão GGGGCC | 30 | 0.4995 | 0.0063 | 0.0039 | 0.0089 | 0.0307 | 0.019 | 0.0438 | 0.1655 | 0.1025 | 0.2357 |
| C9orf72 expansão GGGGCC | 40 | 0.4964 | 0.0246 | 0.0152 | 0.0352 | 0.0813 | 0.0502 | 0.116 | 0.1603 | 0.099 | 0.2288 |
| C9orf72 expansão GGGGCC | 50 | 0.4836 | 0.0581 | 0.0355 | 0.0838 | 0.1199 | 0.0733 | 0.173 | 0.1391 | 0.0851 | 0.2007 |
| C9orf72 expansão GGGGCC | 60 | 0.4518 | 0.0656 | 0.0392 | 0.0974 | 0.0853 | 0.0509 | 0.1265 | 0.086 | 0.0514 | 0.1276 |
| C9orf72 expansão GGGGCC | 70 | 0.4133 | 0.021 | 0.0122 | 0.0323 | 0.0218 | 0.0127 | 0.0335 | 0.0218 | 0.0127 | 0.0335 |

*Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*


**Tabela 10 — Sobrevivência (assintomático) estimada por Kaplan-Meier na coorte simulada, com IC 95% (Greenwood); mediana não atingida quando o risco vitalício é inferior a 50%**

| unidade | n | eventos | risco_vitalicio_km | S(40) | IC95 S(40) | S(50) | IC95 S(50) | S(60) | IC95 S(60) | S(70) | IC95 S(70) | S(80) | IC95 S(80) | mediana_sobrevivencia | idade_90pct_do_risco |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| C9orf72 expansão GGGGCC | 10000 | 1680 | 0.168 | 0.9925 | 0.991–0.994 | 0.9663 | 0.963–0.970 | 0.9098 | 0.904–0.915 | 0.8503 | 0.843–0.857 | 0.8323 | 0.825–0.839 | não atingida | 70.7 |
| qualquer lócus | 10000 | 1680 | 0.168 | 0.9925 | 0.991–0.994 | 0.9663 | 0.963–0.970 | 0.9098 | 0.904–0.915 | 0.8503 | 0.843–0.857 | 0.8323 | 0.825–0.839 | não atingida | 70.7 |

*Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*


**Tabela 7 — Recuperação dos parâmetros de entrada (π, λ, ρ) pelo ajustador de cura mista da Lifelines na coorte simulada de portadores**

| variante | n_portadores | eventos | pi_entrada | lambda_entrada | rho_entrada | delta_sexo | pi_lifelines | lambda_lifelines | rho_lifelines | erro_rel_pi | erro_rel_lambda | erro_rel_rho | weibull_lambda_manifestantes | weibull_rho_manifestantes | mediana_weibull_manifestantes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| C9orf72 expansão GGGGCC | 5042 | 1680 | 0.3327 | 61.5171 | 6.8334 | 1 | 0.3332 | 62.3694 | 6.8018 | 0.0015 | 0.0024 | 0.0046 | 62.3692 | 6.8024 | 59.0977 |

*Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*


**Tabela 4b — Risco condicional não paramétrico (Kaplan-Meier) para um descendente assintomático aos 30 anos**

| unidade | idade_atual | risco_10_anos_km | risco_20_anos_km | risco_vitalicio_km |
|---|---|---|---|---|
| C9orf72 expansão GGGGCC | 30 | 0.0063 | 0.0325 | 0.167 |
| qualquer lócus | 30 | 0.0063 | 0.0325 | 0.167 |

*Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*


## Figuras

![Figura 1 — Rede Bayesiana (DAG) do núcleo estocástico](figuras/figura_01_dag.png)

*Figura 1 — Rede Bayesiana (DAG) do núcleo estocástico. Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*

![Figura 4 — Risco acumulado de manifestação F(t) e sobrevivência S(t) do descendente, com banda de credibilidade de 95% e Kaplan-Meier da coorte simulada](figuras/figura_04_risco_temporal.png)

*Figura 4 — Risco acumulado de manifestação F(t) e sobrevivência S(t) do descendente, com banda de credibilidade de 95% e Kaplan-Meier da coorte simulada. Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*

![Figura 6 — Aderência teórica: probabilidades exatas vs Monte Carlo (PyMC e NumPy), com erro padrão](figuras/figura_06_aderencia.png)

*Figura 6 — Aderência teórica: probabilidades exatas vs Monte Carlo (PyMC e NumPy), com erro padrão. Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*

![Figura 8 — Função de risco instantâneo h(t) por lócus; faixa sombreada = pico de incidência 60–75 anos (Feldman et al., 2022)](figuras/figura_08_hazard.png)

*Figura 8 — Função de risco instantâneo h(t) por lócus; faixa sombreada = pico de incidência 60–75 anos (Feldman et al., 2022). Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*

![Figura 5 — Distribuição simulada da idade de início entre os descendentes que manifestam, por lócus](figuras/figura_05_idade_inicio.png)

*Figura 5 — Distribuição simulada da idade de início entre os descendentes que manifestam, por lócus. Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*
