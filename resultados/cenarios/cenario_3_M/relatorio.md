# Relatório do artefato — Cenário 3 (M): Pai heterozigoto SOD1 p.Ala5Val × mãe com expansão C9orf72 (45 repetições, laudo; exemplo literal do TCC, 4.5)

> AVISO: instrumento experimental de apoio à decisão no aconselhamento genético preditivo da ELA, construído com dados sintéticos e parâmetros populacionais da literatura. Não constitui diagnóstico, não substitui o julgamento clínico e não deve ser usado isoladamente em decisões sobre pacientes.

## Entrada

VCF materno: `cenario_3_mae.vcf` (amostra MAE); VCF paterno: `cenario_3_pai.vcf` (amostra PAI); laudo do C9orf72: mae: 45 repetições; sexo do descendente: M; idade atual sem sintomas: 30.0; motor: pymc; N = 10.000; seed = 42; horizonte = 90 anos.

## Qualidade dos dados (TCC 4.2.3)

- Mãe: montagem GRCh38 (coerente); 5/7 registros aprovados (71%); 2 aprovados encontrados na base de anotação (40%; estado de revisão 2★: 2); classes {'nao_anotada': 3, 'benigna': 1, 'risco': 1}; significado incerto: 0 (0% das anotadas); classificação conflitante: 0 (0%); risco com frequência > 1%: 0.
- Pai: montagem GRCh38 (coerente); 5/7 registros aprovados (71%); 2 aprovados encontrados na base de anotação (40%; estado de revisão 2★: 2); classes {'nao_anotada': 3, 'benigna': 1, 'risco': 1}; significado incerto: 0 (0% das anotadas); classificação conflitante: 0 (0%); risco com frequência > 1%: 0.
- Base de anotação: clinvar_base_consolidada; regra de classe: só Pathogenic/Likely pathogenic sustentam risco; significado incerto e classificações conflitantes não (TCC 4.2.2). Classificação conflitante só sustenta risco pela regra qualificada: mais da metade das classificações contadas na abertura do conflito é patogênica ou provavelmente patogênica e o fenótipo de ELA declara o modo de herança.

## Transmissão do C9orf72 por número de repetições

Alelos do laudo — mãe: 45 repetições (expandida (patogênica)); não dimensionado (normal); pai: não dimensionado (normal); não dimensionado (normal). A transmissão é modelada alelo a alelo, com o número de repetições conservado, e reproduz exatamente a P(portador) da representação por dosagem (diferença 0e+00); o ganho é descritivo. Antecipação desligada no YAML (`genes.C9orf72.antecipacao.ativo: false`): a idade de início não é deslocada. A Tabela 13 explica por que o parâmetro vem desligado. A idade de início não é modelada como função do número de repetições: a literatura é contraditória e a medida no sangue não prediz o início (Tabela 13).

## Resultado

- **SOD1 p.Ala5Val** (dominante; dosagens mãe/pai 0/1): P(portador) = 50.0% (MC 49.5%); penetrância média 53.9% [32.7%–74.4%]; risco vitalício 26.9% [16.3%–37.2%]; idade mediana de início 50.9 anos (p10–p90 MC: 36–63).
- **C9orf72 expansão GGGGCC** (dominante; dosagens mãe/pai 1/0): P(portador) = 50.0% (MC 50.4%); penetrância média 33.3% [20.5%–47.5%]; risco vitalício 16.6% [10.2%–23.7%]; idade mediana de início 57.3 anos (p10–p90 MC: 43–69).
- **Combinado (qualquer lócus, independência)**: P(portador de ≥ 1) = 75.0%; risco vitalício 39.1% [28.8%–48.6%]; idade mediana do primeiro início 52.2 anos. Condicionando ao descendente assintomático aos 30 anos (rejeição de 119 sorteios), P(portador de ≥ 1 lócus) passa de 74.8% para 74.5% e o risco vitalício residual é 38.0%.

## Verificações

Aderência: maior desvio entre Monte Carlo e valor exato = 1.26 erros padrão (limite usual: 4). Coerência: risco vitalício por Kaplan-Meier = SOD1 p.Ala5Val: 26.4%, C9orf72 expansão GGGGCC: 16.9%, qualquer lócus: 38.8%. Recuperação Lifelines: erro relativo máximo em π = 1.2%. Tempo: 4.5 s no total (pymc: 2.11 s; motor cruzado: 0.00 s).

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
| MAE | SOD1 | 21 | 31659783 | C | T | rs121912442 | snv | 0 |  | risco | Pathogenic | 2 | p.Ala5Val | dominante | clinvar_base_consolidada:posicao_alelos | não |  |
| PAI | TARDBP | 1 | 11020000 | G | A |  | snv | 0 |  | nao_anotada |  |  |  |  |  |  |  |
| PAI | TARDBP | 1 | 11020000 | G | T |  | snv | 1 |  | nao_anotada |  |  |  |  |  |  |  |
| PAI | FUS | 16 | 31185000 | A | G |  | snv | 1 |  | nao_anotada |  |  |  |  |  |  |  |
| PAI | SOD1 | 21 | 31659509 | G | T | rs17883296 | snv | 1 |  | benigna | Likely benign | 2 | rs17883296 |  | clinvar_base_consolidada:posicao_alelos | não |  |
| PAI | SOD1 | 21 | 31659783 | C | T | rs121912442 | snv | 1 |  | risco | Pathogenic | 2 | p.Ala5Val | dominante | clinvar_base_consolidada:posicao_alelos | não |  |

*Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*

Registros lidos/aprovados: mãe 7/5, pai 7/5. Reprovações: mãe {'fora_das_regioes': 1, 'filtro_nao_pass': 1, 'dp_baixo': 1, 'gq_baixo': 1}, pai {'fora_das_regioes': 1, 'filtro_nao_pass': 1, 'dp_baixo': 1, 'gq_baixo': 1}. Base de anotação: clinvar_base_consolidada (1458 variantes do ClinVar + 1 da tabela curada).


**Tabela 1b — Vetor genotípico parental: dosagem alélica (0/1/2) por lócus de risco e P(portador) exata; lócus com genótipo não determinado num genitor fica marcado como descartado e não entra no cálculo (TCC 4.3)**

| gene | variante | rs | tipo | heranca | dosagem_mae | dosagem_pai | repeticoes_mae | repeticoes_pai | clnsig | estrelas | fonte | p_portador_exato | descartado | observacao |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SOD1 | p.Ala5Val | rs121912442 | snv | dominante | 0 | 1 |  |  | Pathogenic | 2 | vcf | 0.5 | não |  |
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
| SOD1 p.Ala5Val | 10000 | 0.5 | 0.4954 | 0.4986 | 0.005 | 0.92 | 0.28 | 0.2694 | 0.2638 | 0.2645 | 0.0044 | 1.2624 | 1.1026 | 0.8464 | 0.3576 | 0.0784 | 0.7795 | 50.8673 | 50.4383 | 50.6986 |
| C9orf72 expansão GGGGCC | 10000 | 0.5 | 0.5042 | 0.4985 | 0.005 | 0.84 | 0.3 | 0.1664 | 0.1694 | 0.1691 | 0.0038 | 0.8115 | 0.732 | 0.7056 | 0.4009 | 0.09 | 0.7642 | 57.3045 | 57.5757 | 57.32 |
| qualquer lócus | 10000 | 0.75 | 0.7483 | 0.7463 |  |  |  | 0.3909 | 0.3877 | 0.3865 | 0.0049 | 0.6586 | 0.9055 |  |  |  |  |  | 52.1706 | 52.3247 |

*Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*


**Tabela 3 — Probabilidade de transmissão (portador), penetrância e risco vitalício de manifestação por lócus e combinado, com intervalo de credibilidade de 95% (incerteza da penetrância) e idade de início**

| gene | variante | heranca | dosagem_mae | dosagem_pai | p_portador_exato | p_portador_mc | penetrancia_media | penetrancia_q025 | penetrancia_q975 | p_manifesta_exato | p_manifesta_mc | p_manifesta_q025 | p_manifesta_q975 | idade_mediana_exata | idade_mediana_mc | idade_p10_mc | idade_p90_mc |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SOD1 | SOD1 p.Ala5Val | dominante | 0 | 1 | 0.5 | 0.4954 | 0.5387 | 0.3267 | 0.7436 | 0.2694 | 0.2638 | 0.1633 | 0.3718 | 50.8673 | 50.4383 | 35.6503 | 63.0457 |
| C9orf72 | C9orf72 expansão GGGGCC | dominante | 1 | 0 | 0.5 | 0.5042 | 0.3327 | 0.2048 | 0.4746 | 0.1664 | 0.1694 | 0.1024 | 0.2373 | 57.3045 | 57.5757 | 43.2364 | 68.8388 |
| — | qualquer lócus | independência |  |  | 0.75 | 0.7483 |  |  |  | 0.3909 | 0.3877 | 0.2879 | 0.4861 |  | 52.1706 |  |  |

*Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*


**Tabela 4 — Risco condicional à idade atual sem sintomas: P(portador | assintomático), risco nos próximos 10 e 20 anos e risco vitalício residual, com banda de 95%**

| unidade | idade_atual | p_portador_condicional | risco_10_anos | risco_10_anos_q025 | risco_10_anos_q975 | risco_20_anos | risco_20_anos_q025 | risco_20_anos_q975 | risco_vitalicio | risco_vitalicio_q025 | risco_vitalicio_q975 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| SOD1 p.Ala5Val | 0 | 0.5 | 2.57e-05 | 1.55e-05 | 3.54e-05 | 0.0011 | 0.0007 | 0.0016 | 0.2694 | 0.1626 | 0.3708 |
| C9orf72 expansão GGGGCC | 0 | 0.5 | 1.30e-06 | 8.02e-07 | 1.84e-06 | 0.0001 | 6.65e-05 | 0.0002 | 0.1664 | 0.103 | 0.2368 |
| qualquer lócus | 0 |  | 2.70e-05 | 1.68e-05 | 3.67e-05 | 0.0012 | 0.0008 | 0.0017 | 0.3909 | 0.2879 | 0.4861 |
| SOD1 p.Ala5Val | 20 | 0.4994 | 0.0091 | 0.0055 | 0.0125 | 0.0447 | 0.027 | 0.0616 | 0.2685 | 0.162 | 0.3699 |
| C9orf72 expansão GGGGCC | 20 | 0.4999 | 0.0014 | 0.0009 | 0.002 | 0.01 | 0.0062 | 0.0142 | 0.1663 | 0.103 | 0.2366 |
| qualquer lócus | 20 |  | 0.0105 | 0.0069 | 0.014 | 0.0542 | 0.0364 | 0.0713 | 0.3902 | 0.2873 | 0.4853 |
| SOD1 p.Ala5Val | 30 | 0.4948 | 0.0359 | 0.0216 | 0.0497 | 0.117 | 0.0703 | 0.1617 | 0.2618 | 0.1574 | 0.3619 |
| C9orf72 expansão GGGGCC | 30 | 0.4992 | 0.0086 | 0.0053 | 0.0122 | 0.0389 | 0.0241 | 0.0554 | 0.1651 | 0.1022 | 0.2351 |
| qualquer lócus | 30 |  | 0.0442 | 0.0297 | 0.0582 | 0.1513 | 0.1047 | 0.1964 | 0.3837 | 0.2822 | 0.478 |
| SOD1 p.Ala5Val | 40 | 0.476 | 0.0841 | 0.0498 | 0.1179 | 0.1832 | 0.1085 | 0.2568 | 0.2343 | 0.1387 | 0.3285 |
| C9orf72 expansão GGGGCC | 40 | 0.4949 | 0.0306 | 0.0189 | 0.0437 | 0.0925 | 0.057 | 0.1322 | 0.1579 | 0.0974 | 0.2257 |
| qualquer lócus | 40 |  | 0.1121 | 0.0772 | 0.1467 | 0.2587 | 0.1836 | 0.3318 | 0.3552 | 0.2595 | 0.4461 |
| SOD1 p.Ala5Val | 50 | 0.4279 | 0.1082 | 0.0618 | 0.1575 | 0.1582 | 0.0903 | 0.2303 | 0.164 | 0.0936 | 0.2387 |
| C9orf72 expansão GGGGCC | 50 | 0.479 | 0.0639 | 0.0389 | 0.0925 | 0.1192 | 0.0727 | 0.1728 | 0.1313 | 0.08 | 0.1903 |
| qualquer lócus | 50 |  | 0.1651 | 0.1155 | 0.2166 | 0.2585 | 0.1852 | 0.3335 | 0.2738 | 0.1968 | 0.3517 |
| SOD1 p.Ala5Val | 60 | 0.3585 | 0.056 | 0.0304 | 0.0864 | 0.0625 | 0.0339 | 0.0963 | 0.0626 | 0.034 | 0.0964 |
| C9orf72 expansão GGGGCC | 60 | 0.4434 | 0.0591 | 0.0351 | 0.0884 | 0.0718 | 0.0426 | 0.1073 | 0.072 | 0.0428 | 0.1077 |
| qualquer lócus | 60 |  | 0.1119 | 0.078 | 0.1499 | 0.1298 | 0.0908 | 0.1739 | 0.1301 | 0.091 | 0.1743 |
| SOD1 p.Ala5Val | 70 | 0.3204 | 0.0068 | 0.0036 | 0.0109 | 0.0069 | 0.0037 | 0.011 | 0.0069 | 0.0037 | 0.011 |
| C9orf72 expansão GGGGCC | 70 | 0.4085 | 0.0134 | 0.0078 | 0.0207 | 0.0137 | 0.0079 | 0.0212 | 0.0137 | 0.0079 | 0.0212 |
| qualquer lócus | 70 |  | 0.0202 | 0.0136 | 0.0283 | 0.0205 | 0.0138 | 0.0288 | 0.0205 | 0.0138 | 0.0288 |

*Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*


**Tabela 10 — Sobrevivência (assintomático) estimada por Kaplan-Meier na coorte simulada, com IC 95% (Greenwood); mediana não atingida quando o risco vitalício é inferior a 50%**

| unidade | n | eventos | risco_vitalicio_km | S(40) | IC95 S(40) | S(50) | IC95 S(50) | S(60) | IC95 S(60) | S(70) | IC95 S(70) | S(80) | IC95 S(80) | mediana_sobrevivencia | idade_90pct_do_risco |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SOD1 p.Ala5Val | 10000 | 2638 | 0.2638 | 0.9528 | 0.948–0.957 | 0.8729 | 0.866–0.879 | 0.7814 | 0.773–0.789 | 0.7404 | 0.732–0.749 | 0.7363 | 0.728–0.745 | não atingida | 63.1 |
| C9orf72 expansão GGGGCC | 10000 | 1694 | 0.1694 | 0.9891 | 0.987–0.991 | 0.9585 | 0.954–0.962 | 0.8986 | 0.893–0.904 | 0.8438 | 0.837–0.851 | 0.8309 | 0.823–0.838 | não atingida | 68.8 |
| qualquer lócus | 10000 | 3877 | 0.3877 | 0.942 | 0.937–0.946 | 0.8353 | 0.828–0.842 | 0.7011 | 0.692–0.710 | 0.6252 | 0.616–0.635 | 0.6126 | 0.603–0.622 | não atingida | 64.9 |

*Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*


**Tabela 7 — Recuperação dos parâmetros de entrada (π, λ, ρ) pelo ajustador de cura mista da Lifelines na coorte simulada de portadores**

| variante | n_portadores | eventos | pi_entrada | lambda_entrada | rho_entrada | delta_sexo | pi_lifelines | lambda_lifelines | rho_lifelines | erro_rel_pi | erro_rel_lambda | erro_rel_rho | weibull_lambda_manifestantes | weibull_rho_manifestantes | mediana_weibull_manifestantes |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| SOD1 p.Ala5Val | 4954 | 2638 | 0.5387 | 54.3959 | 5.4648 | 0 | 0.5325 | 54.0337 | 5.4334 | 0.0116 | 0.0067 | 0.0058 | 54.0338 | 5.4333 | 50.5091 |
| C9orf72 expansão GGGGCC | 5042 | 1694 | 0.3327 | 61.5171 | 6.8334 | -1 | 0.336 | 60.7165 | 6.6593 | 0.0098 | 0.0032 | 0.0255 | 60.7165 | 6.6594 | 57.4652 |

*Fonte: elaborado pela autora (2026), a partir do artefato ela_preditivo.*


**Tabela 4b — Risco condicional não paramétrico (Kaplan-Meier) para um descendente assintomático aos 30 anos**

| unidade | idade_atual | risco_10_anos_km | risco_20_anos_km | risco_vitalicio_km |
|---|---|---|---|---|
| SOD1 p.Ala5Val | 30 | 0.0372 | 0.1179 | 0.2561 |
| C9orf72 expansão GGGGCC | 30 | 0.0094 | 0.0401 | 0.1682 |
| qualquer lócus | 30 | 0.0467 | 0.1546 | 0.3803 |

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
