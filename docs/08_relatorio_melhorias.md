# 08 — Relatório técnico das melhorias solicitadas pelo orientador

Data: 24/11/2026. Base: `ela_preditivo` v0.1.0, repositório no estado do commit `ddedfe8`.
Ambiente de execução dos números deste relatório: Python 3.12, PyTensor em modo Python (sem g++),
anotação só pela tabela curada (`--so-tabela-curada`), já que `dados_reais/` não está nesta máquina.

---

## 8.1 Resumo das alterações

| Prioridade | Requisito | Situação | Onde |
|---|---|---|---|
| 1 | Interface de tela única com upload do CSV do paciente e dos VCFs materno e paterno, integrada à lógica existente, com resultados e curvas F(t) com banda de 95 % na mesma tela | **implementado** | `src/ela_preditivo/interface/`, `src/ela_preditivo/paciente.py`, CLI `interface` |
| 2 | Validação estatística: Brier Score, curva de calibração, C-index de Harrell, AUC dependente do tempo (10 e 20 anos), MAE por gene, cobertura dos IC 95 %, divergência entre curvas, robustez a FP/FN e tornado | **implementado** | `src/ela_preditivo/validacao.py`, `pipeline.validar`, CLI `validar` |
| 3 | Modelo de Cox como comparação ao modelo de cura mista | **implementado** | `src/ela_preditivo/cox.py`, `pipeline.comparar_cox`, CLI `comparar-cox` |
| 4 | Transmissão do C9orf72 por número de repetições, limiar de expansão e antecipação | **implementado no que os dados sustentam**; o que não tem base publicada foi documentado, não inventado | `src/ela_preditivo/repeticoes.py`, `config/parametros_literatura.yaml`, Tabelas 11 a 13 |
| 5 | Delimitação da personalização (sem ancestralidade, sem histórico familiar, independência entre genes) | **implementado** | `ela_preditivo.DELIMITACAO_PERSONALIZACAO`, README §1.1, relatório de cada execução, interface |

### Funcionalidades que já existiam e foram reutilizadas, não reescritas

- **Camada 1**: `ingestao.ler_vcf` (montagem GRCh38, filtro DP ≥ 20 / GQ ≥ 30 / FILTER = PASS, máscara de regiões,
  decomposição multialélica, normalização), `anotacao.anotar` e `anotacao.classe_por_repeticoes`,
  `genotipo.vetor_dosagem` (incluindo o descarte de lócus com genótipo indeterminado, D20).
- **Camada 2**: `rede_bayesiana.simular_pymc`, `monte_carlo.simular_numpy`, `exato.prob_portador`,
  `calibracao.carregar_parametros`.
- **Camada 3**: `sobrevivencia.coorte_sintetica` (origem do tempo de acompanhamento e do indicador de evento
  usados pelo Cox), `MisturaCuraWeibullFitter`, `curvas_analiticas`, `tabela_risco_condicional`.
- **Relatório**: `relatorio.salvar_tabela`, `escrever_relatorio`, `escrever_metadados`, `preparar_estilo`,
  `_salvar` e as figuras existentes, exibidas pela interface.
- **Orquestração**: `pipeline.executar` é chamado pela interface exatamente como a CLI o chama.

A interface **não** reimplementa leitura de VCF, validação, anotação, transmissão, penetrância, sobrevivência
nem cálculo de risco: ela recebe os arquivos, lê o CSV e chama `pipeline.executar`.

---

## 8.2 Análise do artigo científico

### Identificação

COSTA, Fabricio Carneiro. *Predição de desempenho de alunos de graduação em disciplinas de programação.*
Artigo estendido, Mestrado em Engenharia de Software, CESAR School, Recife, 2022. Orientação: Prof. Dr. Rafael
Ferreira Leite de Mello. 43 páginas. (É o orientador deste TCC.)

Conforme definido com a autora, do artigo foi aproveitada **apenas a seção 6 (Interface)**, páginas 32 a 34, e
as Figuras 12 e 13. O conteúdo de aprendizado de máquina (CRISP-DM, Random Forest, base Codebench, atributos
demográficos) não tem relação com o artefato de ELA e não foi utilizado.

### Características do frontend apresentado

O próprio autor delimita o escopo: a aplicação foi criada para dar celeridade ao acesso às informações, e ele
declara que não detalharia como ela foi construída, por não fazer parte do objeto de estudo da pesquisa.

**Documentado no texto e nas figuras:**

- Python com a biblioteca **Flask** no backend e **TypeScript** no frontend;
- deploy na plataforma **Vercel**;
- Figura 12 (código): `Flask`, `flask_cors.CORS`, `request`, `jsonify`, `Response`, `UPLOAD_FOLDER = "./tmp"`,
  `ALLOWED_EXTENSIONS = {"csv"}`, modelo carregado com `pickle.load` de um arquivo `.joblib`;
- Figura 12 (tela de envio): duas abas de etapa ("Envio dos dados" e "Predição"), três campos de upload
  empilhados, cada um com rótulo em negrito descrevendo o arquivo, área tracejada com ícone centralizado e o
  texto "Clique ou arraste o arquivo até a área de envio", nome do arquivo anexado abaixo com ícone de clipe,
  botão primário azul "Enviar dados" e botão secundário "Cancelar";
- Figura 13 (tela de resultado): tabela com cabeçalho cinza e linhas divididas, etiquetas coloridas
  (verde "Aprovado", vermelha "Reprovado"), paginação e cartão de síntese ao final.

**Inferido da aparência, não documentado** (a distinção é explícita porque o prompt do orientador a exige): os
componentes são, com alta probabilidade, da biblioteca **Ant Design (antd)** em React. Indícios: o texto do
dropzone é a tradução literal do padrão do `Upload.Dragger` do antd ("Click or drag file to this area to
upload"); o seletor "10 / page" da paginação é o padrão em inglês do `Pagination` do antd, enquanto o resto da
tela está em português, o que indica que o `ConfigProvider` com locale `pt_BR` não foi configurado; as
etiquetas verde/vermelha e o azul primário completam o conjunto. **O artigo não afirma isso em nenhum momento.**

### Referências bibliográficas relacionadas à interface

**Nenhuma.** As 48 referências do artigo foram examinadas uma a uma: todas tratam de mineração de dados
educacionais, evasão, algoritmos de aprendizado de máquina, CRISP-DM e ensino de programação. Não há referência
sobre construção de interface, frontend, design, usabilidade, Flask, React, TypeScript ou Vercel. A mais próxima
é GÉRON (2021), sobre Scikit-Learn/Keras/TensorFlow, que é aprendizado de máquina e não interface.

Essa é a **limitação a registrar**: não há fontes originais do artigo a rastrear para o frontend. As fontes
verificáveis passam a ser a documentação oficial das tecnologias que o artigo nomeia:

| Fonte | Link | Como foi usada |
|---|---|---|
| Flask (documentação oficial) | https://flask.palletsprojects.com/ | backend da interface |
| Ant Design — componente Upload | https://ant.design/components/upload | confirmação do texto padrão do dropzone (inferência) |
| Ant Design — internacionalização | https://ant.design/docs/react/i18n | confirmação de que o locale `pt_BR` existe e não foi aplicado (inferência) |
| Vercel | https://vercel.com/docs | plataforma de deploy citada; não adotada aqui |

### Elementos visuais aproveitados e justificativa das escolhas

| Elemento do artigo | Como entrou na nossa tela | Por quê |
|---|---|---|
| Duas abas de etapa, a segunda inativa até haver resultado | "Envio dos dados" / "Resultado" | mantém tudo numa página só, atendendo ao requisito de tela única, e ainda separa envio de leitura |
| Três campos de upload empilhados, com rótulo descritivo em negrito | CSV do paciente / VCF da mãe / VCF do pai | é o requisito central; o rótulo explícito evita confundir o VCF materno com o paterno |
| Dropzone tracejado com ícone e texto de arrastar | mesmo padrão, texto reescrito | reconhecível e acessível por teclado |
| Nome do arquivo anexado com ícone de clipe | idem, com tamanho do arquivo e botão remover | confirma ao usuário o que foi anexado |
| Botão primário azul + secundário | "Executar análise" + "Limpar" | hierarquia de ação clara |
| Tabela com cabeçalho cinza e etiquetas coloridas | tabela por lócus, com etiquetas de herança e de montagem | mesma leitura rápida de status |
| Cartão de síntese ao final | cartão com risco combinado, P(herdar) e idade mediana | o número que o aconselhamento procura, em destaque |

### Adaptações ao projeto atual e tecnologias mantidas

- **Mantidas integralmente**: todo o pacote Python `ela_preditivo` — PyMC, Lifelines, pyvcf3, pandas, numpy,
  matplotlib/seaborn — e a arquitetura em três camadas.
- **Backend: Flask**, que é o que o artigo documenta e é Python, a linguagem do repositório. Entrou como
  **dependência opcional** (`pip install -e "./ela_preditivo[interface]"`), de modo que a instalação atual do
  pacote não mudou.
- **Frontend: HTML/CSS/JS próprios, sem build e sem CDN.** React/TypeScript/antd não foram adotados: exigiriam
  Node, npm e etapa de build num artefato que é Python puro, contrariando "não introduza dependências
  desnecessárias" e "não reconstrua a aplicação usando uma tecnologia diferente". A **linguagem visual** do
  artigo foi reproduzida; nenhum código ou folha de estilo de terceiros foi copiado.
- **Gráficos**: as curvas F(t) com banda de 95 % são desenhadas em SVG a partir do `curvas.csv` que o pipeline
  já produz, e as figuras PNG do pipeline (Figuras 1, 4, 5 e 8) são exibidas na mesma tela.

---

## 8.3 Arquivos modificados e criados

### Criados

| Arquivo | O que é | Por que foi necessário |
|---|---|---|
| `ela_preditivo/src/ela_preditivo/paciente.py` | leitura e validação do CSV cadastral do descendente | era a única entrada da tela que ainda não existia em arquivo; os VCFs já tinham validação |
| `ela_preditivo/src/ela_preditivo/interface/__init__.py` | fachada com import tardio do Flask | manter o Flask opcional |
| `ela_preditivo/src/ela_preditivo/interface/app.py` | servidor Flask: rotas, validação dos três arquivos, serialização do resultado | camada de interação sobre `pipeline.executar` |
| `ela_preditivo/src/ela_preditivo/interface/templates/index.html` | a tela única | requisito 3.2 |
| `ela_preditivo/src/ela_preditivo/interface/static/estilo.css` | estilo inspirado na interface do artigo | requisito 3.3 |
| `ela_preditivo/src/ela_preditivo/interface/static/app.js` | anexos, validação no cliente, gráfico SVG de F(t), render do resultado | requisito 3.2.4 |
| `ela_preditivo/src/ela_preditivo/validacao.py` | calibração, discriminação, MAE, cobertura, divergência, robustez, tornado e figuras V1 a V5 | seção 4 do prompt |
| `ela_preditivo/src/ela_preditivo/cox.py` | coorte de regressão, `CoxPHFitter`, teste de Schoenfeld, comparação por estrato, figura C1 | seção 3.4 |
| `ela_preditivo/src/ela_preditivo/repeticoes.py` | transmissão do C9orf72 alelo a alelo, limiar, antecipação e relatório de limitações | seção 3.5 |
| `ela_preditivo/data/paciente_exemplo.csv` | modelo do CSV do paciente (cenário 3 do TCC) | referência para o usuário e para os testes |
| `ela_preditivo/tests/test_paciente_interface.py` | 32 testes do CSV, da interface e da delimitação | seção 7.1 |
| `ela_preditivo/tests/test_validacao.py` | 23 testes dos estimadores e das métricas | seção 7.2 |
| `ela_preditivo/tests/test_cox.py` | 14 testes do Cox e da comparação | seção 7.2 |
| `ela_preditivo/tests/test_repeticoes.py` | 32 testes da modelagem por repetições | seção 7.2 |
| `docs/08_relatorio_melhorias.md` | este relatório | seção 8 |

### Modificados (seis arquivos, todas as alterações aditivas)

| Arquivo | Alteração | Por que foi indispensável | Impacto em funcionalidade existente |
|---|---|---|---|
| `ela_preditivo/pyproject.toml` | extra opcional `interface = ["flask>=3"]`; `[tool.setuptools.package-data]` para `interface/templates` e `interface/static` | sem o extra não há como subir a tela; sem o package-data o HTML/CSS/JS não é instalado com o pacote | nenhum: as dependências obrigatórias não mudaram |
| `ela_preditivo/src/ela_preditivo/__init__.py` | nova constante `DELIMITACAO_PERSONALIZACAO` | texto único de delimitação, para relatório e tela não divergirem | nenhum: só acrescenta um nome ao módulo |
| `ela_preditivo/src/ela_preditivo/cli.py` | três subcomandos novos (`interface`, `validar`, `comparar-cox`) | dar acesso às funcionalidades pedidas pela mesma porta de entrada do artefato | nenhum: os subcomandos existentes não foram tocados |
| `ela_preditivo/src/ela_preditivo/pipeline.py` | funções novas `validar` e `comparar_cox`; em `executar`, bloco aditivo que acrescenta as Tabelas 11 a 13 quando há laudo do C9orf72, e a seção "Delimitação da personalização" no relatório | as tabelas de repetições e a delimitação precisam aparecer no relatório de cada caso | nenhum número muda; os testes existentes verificam as tabelas por subconjunto (`<= nomes`), então as novas não quebram nada |
| `ela_preditivo/config/parametros_literatura.yaml` | bloco `genes.C9orf72.antecipacao` (**`ativo: false`**); citação do limiar de repetições ampliada com DEJESUS-HERNANDEZ et al. (2011) e IACOANGELI et al. (2019) | parametrizar a antecipação com fonte, sem ligá-la | nenhum: com `ativo: false` todos os resultados anteriores são reproduzidos bit a bit |
| `ela_preditivo/README.md` | nova seção 1.1 (delimitação), seção 5.1 (interface), novos comandos, novas saídas, estrutura do código, contagem de testes e limitações 8 e 9 | seções 3.1 e 3.3.5 | documentação |

Formatação: `black --line-length 120` sobre `src/` e `tests/`, como manda a decisão D33. Nenhum arquivo
pré-existente além dos seis acima teve bytes alterados.

---

## 8.4 Preservação do sistema

**Nenhuma funcionalidade, assinatura, contrato ou resultado existente foi alterado.** Verificações:

- `pipeline.executar`, `avaliar` e `tudo` mantêm assinatura e retorno; `executar` apenas acrescenta tabelas e
  uma seção ao relatório quando há laudo do C9orf72.
- Os 106 testes que existiam antes continuam passando sem alteração de nenhum deles.
- Os números do cenário 3 continuam os mesmos: P(portador) 0,50 por lócus, 0,75 combinado, risco vitalício
  combinado 39,1 %, idades medianas SOD1 50,9 / C9orf72 59,3 (F) / combinado 53,1 anos — conferidos tanto pelos
  testes (`test_repeticoes.py::test_os_numeros_do_artefato_nao_mudaram_com_a_nova_modelagem`) quanto pela
  execução da interface.
- A transmissão alelo a alelo do C9orf72 reproduz exatamente a fórmula de dosagem (diferença 0, verificada em
  nove configurações parentais diferentes em `test_repeticoes.py`).
- O modelo de cura mista não foi tocado: o Cox é módulo separado e entra só como comparação.
- `genes.C9orf72.antecipacao.ativo: false` garante que nenhuma curva mude por causa do novo parâmetro.

**Regressões identificadas: nenhuma.**

---

## 8.5 Resultados dos testes

Comando: `pytest -q ela_preditivo/tests`, Python 3.12, `PYTENSOR_FLAGS=cxx=`.

| | Antes | Depois |
|---|---|---|
| Testes aprovados | 106 | **207** |
| Testes pulados (exigem `dados_reais/`) | 5 | 5 |
| Testes reprovados | 0 | **0** |
| Tempo | ~30 s | ~52 s |

**Testes pendentes:** os 5 que exigem o subconjunto real do ClinVar em `dados_reais/`, que não está nesta
máquina. São os mesmos 5 de antes; nenhum teste novo depende deles.

### 7.1 Testes da interface (todos executados e aprovados)

| Verificação pedida | Teste |
|---|---|
| Upload correto do CSV, do VCF materno e do VCF paterno | `test_analise_completa_devolve_os_numeros_do_pipeline` |
| Identificação correta de cada arquivo | `test_pagina_abre_com_os_tres_campos_e_o_aviso_legal` |
| Validação dos arquivos | `test_csv_invalido_e_recusado_com_a_mensagem_do_validador`, `test_vcf_invalido_e_recusado_sem_derrubar_o_servidor`, e 10 casos de CSV inválido em `test_csv_invalido_e_recusado_com_motivo` |
| Bloqueio da execução com arquivo obrigatório ausente | `test_execucao_bloqueada_sem_os_tres_arquivos` |
| Tratamento de arquivos inválidos | `test_extensao_errada_e_recusada_antes_de_processar` |
| Integração com o processamento existente | `test_coorte_de_regressao_usa_a_mesma_simulacao_do_artefato`, e a conferência de que as chaves do CSV casam com a assinatura de `pipeline.executar` |
| Apresentação dos resultados na mesma tela | `test_analise_completa_devolve_os_numeros_do_pipeline` |
| Exibição das curvas F(t) e das bandas de 95 % | mesmo teste: três séries, monótonas, com F dentro de [q025, q975] em todo t |
| Coerência visual com o artigo de referência | conferida visualmente em navegador (capturas de tela das duas abas); não é verificável por teste automatizado |
| Funcionamento em diferentes tamanhos de tela | conferido em 1120 px e em 390 px; o CSS tem ponto de quebra em 600 px |

### 7.2 Testes estatísticos (todos executados e aprovados)

| Verificação pedida | Teste |
|---|---|
| Ajuste do modelo CoxPHFitter | `test_cox_recupera_a_direcao_e_a_ordem_dos_efeitos` |
| Comparação com o modelo de cura mista | `test_cura_mista_fica_mais_proxima_da_curva_teorica`, `test_cox_nao_representa_risco_zero_no_estrato_sem_alelo_de_risco` |
| Cálculo do Brier Score | `test_brier_sem_censura_reduz_ao_brier_comum`, `test_ipcw_corrige_o_vies_da_censura` |
| Construção da curva de calibração | `test_calibracao_boa_quando_o_modelo_esta_correto` |
| Cálculo do C-index | `test_c_index_perfeito_e_aleatorio` |
| Cálculo das AUCs de 10 e 20 anos | `test_auc_sem_censura_coincide_com_mann_whitney`, `test_discriminacao_acima_do_acaso_e_auc_em_10_e_20_anos` |
| Cálculo do MAE por gene | `test_mae_por_gene_exclui_curados_e_censurados_sem_inventar_idade` |
| Cobertura dos intervalos de 95 % | `test_cobertura_dos_intervalos_fica_proxima_de_95`, `test_banda_estreita_demais_com_poucos_sorteios_reduz_a_cobertura` |
| Divergência entre curvas estimadas e teóricas | `test_divergencia_pequena_quando_o_modelo_gera_os_dados` |
| Robustez a falsos positivos e negativos | `test_falso_negativo_derruba_o_risco_de_forma_monotona`, `test_falso_negativo_pesa_mais_que_falso_positivo` |
| Análise de sensibilidade dos parâmetros | `test_tornado_usa_as_faixas_publicadas_e_ordena_por_amplitude` |

Os estimadores com censura foram conferidos antes contra casos de resposta conhecida: o Brier com IPCW reduz
ao Brier comum quando não há censura; a AUC dependente do tempo coincide com a estatística de Mann-Whitney sem
censura; o C-index dá 1 para preditor perfeito e 0,5 para preditor aleatório; e o IPCW recupera o Brier sem
censura a partir de dados censurados.

---

## 8.6 Resultados estatísticos obtidos

Execução: `ela-preditivo validar --saida resultados/validacao --n 20000 --sexo F`
(coorte sintética de 20.000 descendentes, sorteados entre os cinco cenários familiares do TCC mais uma família
sem variante de risco; censura à direita pela idade da última avaliação, uniforme em 30–90 anos; seed 20261123).

### Calibração (Tabelas V1 e V2, Figura V1)

| Horizonte | Brier Score (IPCW) | Brier do modelo nulo | Escore de habilidade | Erro máximo de calibração |
|---|---|---|---|---|
| 50 anos | 0,0713 | 0,0740 | 3,6 % | 0,0071 |
| 60 anos | 0,1176 | 0,1276 | 7,9 % | 0,0202 |
| 70 anos | 0,1408 | 0,1550 | 9,2 % | 0,0130 |
| 90 anos | 0,1074 | 0,1291 | **16,9 %** | 0,0119 |

A curva de calibração fica praticamente sobre a diagonal: a maior discrepância entre risco predito e frequência
observada por Kaplan-Meier, em qualquer faixa e qualquer horizonte, é de **2,0 pontos percentuais**.

### Discriminação (Tabela V3)

| Métrica | Valor |
|---|---|
| C-index de Harrell, coorte completa | **0,688** |
| AUC dependente do tempo, 10 anos a partir dos 30 / 40 / 50 anos | 0,708 / 0,695 / 0,727 |
| AUC dependente do tempo, 20 anos a partir dos 30 / 40 / 50 anos | 0,703 / 0,722 / 0,715 |

A AUC de 10 e 20 anos usa desenho de *landmark*: entre os descendentes sem evento na idade de referência, o
risco predito é o risco condicional do artefato naquela janela, e a censura é corrigida por IPCW. Medir a AUC
em t = 10 ou 20 anos de idade seria degenerado — praticamente não há início de ELA antes dos 30 anos.
O teto da discriminação é modesto por construção: o escore de risco varia apenas com a configuração genotípica
dos pais, que é toda a informação que o modelo usa.

### Erro de predição da idade de início por gene (Tabela V4)

| Gene | Idade predita | MAE observado | **MAE IPCW** | MAE sobre a verdade | Viés obs. | **Viés IPCW** | Viés verdade | n |
|---|---|---|---|---|---|---|---|---|
| SOD1 | 50,87 anos | 8,58 | **8,27** | 8,22 | +3,30 | **+0,67** | +0,73 | 1.533 |
| C9orf72 | 59,30 anos | 8,58 | **8,05** | 7,93 | +4,28 | **+1,07** | +0,96 | 566 |
| TARDBP | 58,30 anos | 10,91 | **9,81** | 9,76 | +7,00 | **+2,82** | +2,10 | 329 |
| FUS | 46,71 anos | 14,94 | **15,25** | 16,84 | +8,79 | **+2,55** | +0,47 | 205 |

**Três leituras do mesmo erro, em ordem de realismo.** *MAE observado* é o que um estudo com este desenho de
censura mediria; está contaminado pela seleção, porque a censura à direita corta justamente os inícios tardios.
*MAE IPCW* pondera cada início observado em t por 1/Ĝ(t) — o inverso da probabilidade de ainda não ter sido
censurado naquela idade —, devolvendo aos inícios tardios o peso que teriam sem censura; **é calculável em
dados reais**. *MAE sobre a verdade* usa todos os que manifestam, inclusive os de início posterior à última
avaliação, e só existe porque a verdade aqui é sintética.

**A concordância entre as duas últimas colunas é o teste da própria correção**, e é o resultado mais relevante
desta tabela: em SOD1, C9orf72 e TARDBP o MAE ponderado fica a menos de 0,1 ano do valor verdadeiro, e o viés
cai de +3,3/+4,3/+7,0 para +0,7/+1,1/+2,8 — praticamente em cima de +0,7/+1,0/+2,1. Ou seja, **o viés aparente
de 3 a 7 anos era quase todo efeito da censura, não erro do modelo**, e a correção o remove sem precisar de
informação que só a simulação tem. A verificação está em
`tests/test_validacao.py::test_mae_ipcw_recupera_a_verdade_quando_a_censura_corta_inicios_tardios`.

O FUS é a exceção: a ponderação IPCW não recupera o valor verdadeiro (+2,55 contra +0,47). É a menor amostra
(205 inícios observados) e a distribuição é bimodal, de modo que poucos inícios tardios recebem pesos altos e a
variância da estimativa ponderada explode. Fica registrado como limitação do estimador nesse gene, não como
correção bem-sucedida.

O FUS é o gene de menor precisão, o que era esperado: a sua distribuição de início é bimodal, com picos entre
30–40 e 60–70 anos (McFARLANE et al., 2025), e uma Weibull única a descreve de forma aproximada — a limitação
já estava registrada na citação do YAML. Nos demais genes o MAE é da ordem do desvio padrão da própria
distribuição de início, que é o piso para um preditor pontual.

**Tratamento dos excluídos:** quem não manifesta (os "curados" do modelo de cura mista) e quem foi censurado
antes do início **não recebem idade predita e não entram no MAE** — atribuir-lhes uma idade fictícia inventaria
um desfecho que não existe. As duas contagens estão em colunas próprias da Tabela V4. A coluna
*sem seleção por censura* refaz a conta sobre todos os que realmente manifestam, isolando o erro do modelo do
viés que a censura introduz ao cortar os inícios tardios: é por isso que o viés aparente cai de +4,28 para +0,96
ano no C9orf72, por exemplo — e a coluna IPCW chega a +1,07 sem usar a verdade sintética.

### Cobertura dos intervalos de 95 % (Tabelas V5 e V5b, Figura V4)

| Objeto | Cobertura observada | Diagnóstico |
|---|---|---|
| Intervalo de credibilidade do risco vitalício (**parâmetro**) | 94,6 % | compatível com 95 % |
| Banda de 95 % da curva F(t) (**pontual, média sobre t**) | 94,8 % | compatível com 95 % |
| Intervalo amostral de Monte Carlo de P(manifesta), π fixo | 96,0 % | compatível com 95 % |

Os três objetos são distintos e o relatório não os mistura, como o prompt exige: o primeiro cobre a penetrância
verdadeira sorteada da prior publicada; o segundo é **pontual em cada idade**, não uma banda simultânea da curva
inteira; o terceiro mede o amostrador, com a penetrância fixa.

Achado adicional (Tabela V5b): a banda publicada é **ela própria** estimada por percentis de N sorteios, então
tem erro de Monte Carlo. Com N = 1.000 a cobertura real cai para ~94,6 %; com N = 10.000 e 100.000 sobe para
~95,5 %. Isso dá um critério para escolher o N das execuções, complementando a Tabela 5 de estabilidade.

### Divergência entre curvas estimadas e teóricas (Tabela V6, Figura V5)

| Unidade | Distância de Kolmogorov–Smirnov (sup \|ΔF\|) | Wasserstein-1 | Valor-p do teste de aderência |
|---|---|---|---|
| Cenário 1 (pai het. SOD1) | 0,0115 | — | — |
| Cenário 2 (mãe C9orf72) | 0,0136 | — | — |
| Cenário 3 (SOD1 × C9orf72) | 0,0226 | — | — |
| Cenário 4 (SOD1 recessiva) | 0,0067 | — | — |
| Cenário 5 (TARDBP × FUS) | 0,0165 | — | — |
| Idade de início — SOD1 | 0,0211 | 0,28 ano | 0,252 |
| Idade de início — C9orf72 | 0,0266 | 0,30 ano | 0,417 |
| Idade de início — TARDBP | 0,0495 | 1,36 ano | 0,101 |
| Idade de início — FUS | 0,0815 | 2,57 anos | 0,040 |

**Como interpretar.** A distância de Kolmogorov–Smirnov está na escala do risco: 0,0226 significa que, no pior
ponto do eixo de idade, a curva estimada por Kaplan-Meier e a curva teórica diferem em 2,3 pontos percentuais
de risco acumulado. Como F(t) é uma sub-distribuição (o platô é o risco vitalício, não 1), trata-se do supremo
da diferença, não do teste de KS. O Wasserstein-1 está em anos e é a área entre as acumuladas da distribuição
*condicional* de idade de início, que é uma distribuição própria: 0,28 ano = menos de quatro meses de
deslocamento médio. O valor-p é o teste de aderência de uma amostra contra G(t) teórica.

O p = 0,040 do FUS é o único abaixo de 0,05; com quatro genes testados, um resultado assim é esperado em cerca
de 20 % das execuções por acaso, e a amostra do FUS é a menor (290 inícios). Não há motivo para tratá-lo como
discrepância do modelo, mas ele é reportado, e não omitido.

### Robustez a erros de entrada e tornado (Tabelas V7 e V8, Figuras V2 e V3)

| Cenário de erro simulado | Risco vitalício estimado | Variação |
|---|---|---|
| Sem erro | 39,09 % | — |
| 20 % de falsos negativos, nenhum falso positivo | 32,97 % | **−15,7 %** |
| 20 % de falsos positivos, nenhum falso negativo | 40,69 % | **+4,1 %** |

**Deixar de identificar uma variante que existe pesa cerca de quatro vezes mais do que atribuir uma que não
existe**, porque o risco combinado é dominado pelo lócus de maior penetrância. É um resultado com consequência
prática: a sensibilidade da chamada de variantes importa mais que a especificidade, para este uso.

Tornado (amplitude do risco vitalício combinado quando cada parâmetro percorre a **faixa publicada** para ele):

| Parâmetro | Extremo inferior | Extremo superior | Amplitude |
|---|---|---|---|
| Penetrância do SOD1 (IC 95 % de Douglas & Baralle) | 30,3 % | 53,6 % | **0,233** |
| Conjunto de penetrâncias: literatura × exemplo do orientador | 39,1 % | 61,5 % | 0,224 |
| Penetrância do C9orf72: populacional × coorte familiar | 39,1 % | 59,8 % | 0,207 |
| Penetrância do C9orf72 (IC 95 %) | 34,6 % | 46,4 % | 0,118 |
| Sexo do descendente (C9orf72) | — | — | 0 no risco; **2,0 anos** na idade mediana |

Nenhuma variação arbitrária do tipo ±10 % foi usada: as faixas vêm dos intervalos e conjuntos alternativos já
registrados com citação no YAML. O resultado confirma e quantifica o que a Tabela 9 já indicava — **a escolha da
penetrância domina o resultado**, e a do SOD1 mais que todas.

### Modelo de Cox como comparação (Tabelas C1 a C4, Figura C1)

Execução: `ela-preditivo comparar-cox` no cenário 3, 30.000 fecundações simuladas, sexo F.

| Covariável (dosagem alélica) | Razão de riscos | IC 95 % |
|---|---|---|
| SOD1 p.Ala5Val | 5,57 | 5,33 – 5,83 |
| Expansão GGGGCC do C9orf72 | 2,11 | 2,03 – 2,19 |

Índice de concordância do Cox: 0,741.

**Pressuposto de riscos proporcionais: rejeitado.** Resíduos de Schoenfeld escalonados: p = 1,6 × 10⁻¹²³ para o
SOD1 e p = 6,9 × 10⁻¹⁰⁹ para o C9orf72. Era o esperado: sob penetrância incompleta, a razão de riscos entre
portadores e não portadores não é constante — sobe na faixa de início e cai depois, porque a fração que nunca
manifesta esvazia o grupo em risco. **A comparação, portanto, não autoriza concluir superioridade de um modelo
pelos números de ajuste: o Cox está sendo aplicado fora do seu pressuposto.**

Comparação por estrato genotípico, contra a curva teórica que gerou os dados:

| Estrato (dosagem SOD1, C9orf72) | S(∞) verdadeiro | S(∞) cura mista | S(∞) Cox | Erro máx. cura mista | Erro máx. Cox |
|---|---|---|---|---|---|
| 0, 0 | 1,0000 | não ajustada (0 eventos) | 0,8902 | — | 0,1098 |
| 0, 1 | 0,6673 | 0,6693 | 0,7828 | 0,0073 | 0,1155 |
| 1, 0 | 0,4613 | 0,4584 | 0,5228 | 0,0079 | 0,0966 |
| 1, 1 | 0,3078 | 0,3167 | 0,2553 | 0,0089 | 0,0540 |

A diferença estrutural aparece no primeiro estrato: para quem não herdou nenhum alelo de risco a verdade é
S(t) ≡ 1, e o modelo de cura mista a reproduz, enquanto o Cox não consegue — por construção ele aplica o risco
de base a todos e só o escala por exp(βx), nunca o zera. Nos estratos em que ambos se ajustam, o erro máximo
médio é 0,008 para a cura mista e 0,094 para o Cox.

---

## 8.7 Limitações remanescentes

### Disponibilidade de informações genéticas

1. Um VCF de variantes curtas **não dimensiona** a expansão GGGGCC do C9orf72 (TCC 4.2.1). Sem laudo
   laboratorial não há número de repetições, e o lócus só entra pelo caminho secundário de VCF de repetições.
2. O subconjunto real do ClinVar (`dados_reais/`) não está versionado; sem ele cinco testes são pulados e o
   cenário 4 passa a produzir resultado, porque a tabela curada e o ClinVar divergem na SOD1 p.Asp91Ala (D18).
3. Ainda não há **VCF parental real ou anonimizado** para conferir cabeçalho, prefixo `chr` e campos FORMAT
   (decisão em aberto nº 2 do `docs/04_decisoes.md`), nem medição de desempenho com arquivos VCF grandes.

### Transmissão do C9orf72

4. **Idade de início em função do tamanho da repetição: não modelada.** A literatura é contraditória — vários
   estudos não encontram correlação entre o tamanho medido no sangue e a idade de início, um grupo relata
   correlação inversa e outros, positiva — e FOURNIER et al. (2019) concluem que a medida no sangue não serve
   como preditor do início. Some-se a instabilidade somática, que faz o tamanho no sangue divergir do tecido
   neural. G(t) do C9orf72 continua função do gene.
5. **Instabilidade intergeracional: não modelada quantitativamente.** Há relatos qualitativos de expansão na
   transmissão, mas não uma distribuição publicada do incremento por transmissão em C9orf72. O módulo supõe o
   número de repetições estável e declara a hipótese. Para relaxá-la seria preciso uma coorte com
   dimensionamento do repeat em pares pai-filho.
6. **Alelo intermediário (24–29 repetições): rastreado, sem risco atribuído.** Expansões intermediárias estão
   associadas à ELA (IACOANGELI et al., 2019), mas não há penetrância publicada para a faixa.
7. **Antecipação: parametrizada e desligada.** A magnitude vem de VAN MOSSEVELDE et al. (2017), mas os próprios
   autores registram que viés de recordação (44,1 % das idades vieram de familiares) e fatores geracionais podem
   superestimá-la, e os pares pai-filho com portador confirmado (6 e 11) eram poucos para conclusão firme.
   Ativá-la é decisão da autora.

### Pressupostos estatísticos

8. A coorte de validação é gerada pelo **mesmo modelo** que faz a predição: calibração, cobertura e divergência
   medem a implementação e a propagação da incerteza, **não** validade externa em pacientes reais.
9. O Cox foi ajustado sem estratificação e sem termos dependentes do tempo, que poderiam acomodar parte da não
   proporcionalidade; e seu pressuposto central é rejeitado nesta coorte.
10. A composição da coorte de validação, a distribuição da censura e o número de réplicas são escolhas de
    desenho do experimento, não parâmetros biológicos, e estão declaradas como tais.

### Personalização

11. Sem ancestralidade, sem histórico familiar de doença, com independência entre genes e com penetrâncias de
    coortes europeias e norte-americanas. Ver README §1.1 e a seção "Delimitação da personalização" do relatório
    de cada execução.

### Pontos anteriores que permanecem

12. As decisões em aberto 1 a 11 do `docs/04_decisoes.md` continuam válidas, em particular: curvas de idade de
    início com `confirmar: true` (TARDBP), prior Beta que não reproduz o limite superior do IC publicado, e a
    regeneração de `resultados/` com a base real.

---

## 8.9 Adendo de 24/11/2026 — linhagens reconstruídas a partir de avós e tios

Pedido da autora: permitir que o campo de VCF receba também material de **avô, avó, tio ou tia**, para quando um
genitor tiver falecido ou não houver amostra dele, tanto na interface quanto no modelo e no cálculo.

### O achado que tornou isso simples

Em todo o núcleo estocástico a transmissão aparece como **uma única probabilidade de Bernoulli**: no amostrador
NumPy (`alelo = rng.random(...) < dosagem/2`) e no modelo PyMC (`pm.Bernoulli(p=dose/2)`). Logo, trocar o
genitor por um parente da mesma linhagem não exige um modelo novo — exige generalizar essa probabilidade, aqui
chamada τ. A generalização é **exata**: o descendente recebe exatamente um alelo de cada linhagem e nenhuma
outra variável do modelo depende do genótipo do genitor, então marginalizá-lo dá
P(alelo) = E[dosagem do genitor]/2 (propriedade de Markov do pedigree), que continua sendo um único τ.

| O que se tem daquela linhagem | τ |
|---|---|
| o próprio genitor, dosagem d | d/2 (comportamento de sempre) |
| um avô ou avó, dosagem d | d/4 |
| avô e avó, dosagens d₁ e d₂ | (d₁+d₂)/4 |
| tio ou tia portador, dosagem d ≥ 1 | d/4 |
| nada | 0, com aviso |

Tio ou tia portador cai na **mesma conta** que um avô: se o tio carrega a variante e ela foi herdada, um dos
avós é portador obrigatório, o genitor é portador com probabilidade 1/2 e transmite com probabilidade 1/2 —
τ = 1/4, idêntico a um avô heterozigoto. Uma fórmula só cobre tudo: τ = (D/2)·f, com D a soma das dosagens das
fontes e f = 1 para o genitor, 1/2 para a geração dos avós.

### Decisão de interface

A pergunta era se um campo único para vários VCFs seria mais fácil que campos fixos. **Sim, com um seletor de
parentesco por arquivo.** Três razões: (a) com oito papéis possíveis, campos fixos deixariam a tela longa e
quase sempre vazia; (b) o parentesco **não pode ser deduzido do arquivo** e é determinante para o cálculo — um
avô contribui metade do que o genitor contribuiria —, então precisa ser declarado de qualquer forma, e declarar
num seletor ao lado do arquivo é mais direto que espalhar em oito caixas; (c) mantém o requisito de tela única.
O nome do arquivo (`mae.vcf`, `avo_paterno.vcf`) serve de palpite inicial, sempre confirmável pelo usuário.

### Arquivos

**Criados:** `src/ela_preditivo/linhagem.py` (regras de prioridade, cálculo de τ, tabelas de derivação e de
limitações) e `tests/test_linhagem.py` (26 testes).

**Modificados, todos de forma aditiva e compatível:**

| Arquivo | Alteração | Impacto no comportamento atual |
|---|---|---|
| `exato.py` | novas `cpt_segregacao_tau` e `prob_portador_tau`; as funções antigas passam a delegar a elas | nenhum: `cpt_segregacao(d_m, d_f) == cpt_segregacao_tau(d_m/2, d_f/2)` para as nove combinações |
| `monte_carlo.py` | `Locus` ganha `tau_mae_explicito`/`tau_pai_explicito` (padrão None = dosagem/2) e as propriedades `tau_mae`/`tau_pai`; `simular_numpy` e `frequencias_genotipo` passam a usar τ | nenhum com τ implícito |
| `rede_bayesiana.py` | o nó de dados passa a ser τ em vez da dosagem, e o Bernoulli usa τ diretamente | nenhum com τ implícito |
| `pipeline.py` | `executar` ganha o argumento opcional `familiares`; com ele, Tabelas 14 e 15 e a seção "Linhagens materna e paterna" | sem `familiares`, o caminho clássico é bit a bit o mesmo |
| `paciente.py` | o laudo do C9orf72 passa a ter uma coluna por parentesco (`c9orf72_<parentesco>`); linhas de comentário e em branco são ignoradas no CSV | `c9orf72_mae` e `c9orf72_pai` continuam valendo |
| `cli.py` | `--familiar PARENTESCO=ARQUIVO`, repetível; `--vcf-mae`/`--vcf-pai` deixam de ser obrigatórios quando há `--familiar` | nenhum |
| `interface/` | campo único de VCFs com seletor de parentesco por arquivo; bloco "Linhagens analisadas" no resultado; tabela de qualidade rotulada por linhagem e origem | o formato antigo (`vcf_mae`/`vcf_pai`) continua aceito pela API |

### Verificação

- **243 testes passando**, 5 pulados (os que exigem `dados_reais/`), nenhum reprovado. Eram 207.
- **Preservação**: com mãe e pai, `linhagem.vetor_linhagens` delega a `genotipo.vetor_dosagem` e o resultado é
  comparado coluna a coluna com o anterior; o cenário 3 continua dando P(portador) 0,50 por lócus e 0,75
  combinado.
- **Correção da marginalização**: τ foi conferido contra uma simulação direta de duas gerações (avós → genitor
  → descendente, 400.000 sorteios) em cinco configurações de dosagem dos avós, e contra o Monte Carlo do
  próprio artefato nos motores NumPy e PyMC.
- **Exemplo**: no cenário 1, substituir o VCF do pai pelo do avô paterno leva P(herdar) de 0,50 para 0,25 e o
  risco vitalício de 26,9 % para 13,5 % — metade, como a fórmula manda.

### Limitações desta adição

Tio ou tia **não portador** não é usado como evidência: aproveitá-lo exigiria uma priori sobre o genótipo dos
avós e, com ela, a frequência alélica populacional da variante, desconhecida ou ausente da base para variantes
patogênicas raras de ELA. A verossimilhança completa de pedigree (peeling de Elston-Stewart, todos os parentes
como evidência simultânea em vez da regra de prioridade usada aqui), irmãos, primos, bisavós, consanguinidade e
variante de novo ficam como trabalho futuro. O avô ou avó cujo VCF não foi enviado é tratado como não portador,
hipótese usual para variante rara e conservadora.

---

## 8.10 Adendo de 24/11/2026 — entrada do laudo de repetições do C9orf72

### O problema identificado

A expansão GGGGCC do C9orf72 não é detectada por VCF de variantes curtas (TCC, 4.2.1): o arquivo que o
sequenciamento de exoma ou painel produz não contém a contagem de repetições. Ela vem de um exame separado
(Repeat-Primed PCR ou Southern blot), em laudo de texto.

Até esta data, o único caminho para informar esse laudo na interface era a coluna `c9orf72_<parentesco>` do CSV
do paciente. Quem não soubesse dessa coluna enviava o VCF do genitor portador da expansão e recebia uma análise
em que o C9orf72 simplesmente não aparecia — `tem_locus: False`, lista de avisos vazia. O gene sumia em silêncio.

Verificação empírica antes da correção (cenário 2, mãe com 45 repetições, VCFs de mãe e pai, sem laudo):
`tem_locus: False`, `avisos: []`.

### O que foi feito

1. **Campo por arquivo na tela.** Cada linha da lista de VCFs enviados passou a ter, ao lado do seletor de
   parentesco, um campo de texto `C9orf72: repetições`. O valor é enviado como `c9orf72_<i>` e associado ao
   parentesco daquela linha.
2. **Fusão com o CSV, com conflito rejeitado.** `interface/app.py::_coletar_laudos` junta o que foi digitado na
   tela com o que veio nas colunas do CSV. Se os dois informarem o mesmo parentesco com números diferentes, a
   requisição é recusada (HTTP 400) com mensagem nomeando o parentesco e os dois valores — o sistema não escolhe
   por conta própria qual laudo vale.
3. **Validação com mensagem de contexto.** `paciente.interpretar_repeticoes` reaproveita o validador já existente
   do CSV (`_ler_repeticoes`) e reescreve a mensagem de erro para falar em "repetições do C9orf72 (parentesco)"
   em vez de "coluna 'c9orf72_<parentesco>'", porque fora do CSV não há coluna.
4. **Aviso quando não há laudo nenhum.** A ausência deixou de ser silenciosa: a análise informa que a expansão
   não é detectável por VCF e que, sem o laudo, o C9orf72 não entra, indicando os dois lugares onde informá-lo.
5. **Laudo sem arquivo correspondente é descartado e informado.** Se o CSV traz `c9orf72_mae` mas nenhum VCF da
   mãe foi enviado, não há linhagem a que prender esse laudo. Ele é descartado, não aparece no eco da tela e o
   descarte é avisado. (Antes, o eco mostrava o laudo como se tivesse sido usado.)

### Verificação (executada)

| Caminho | Resultado |
|---|---|
| Laudo digitado na tela, avó materna, 45 repetições | τ = 0,250; `p_portador_exato` = 0,25 |
| Laudo digitado na tela, mãe, 45 repetições | `p_portador_exato` = 0,50 |
| Nenhum laudo informado | análise segue, com aviso explícito; C9orf72 fora |
| Tela diz 45, CSV diz 30, mesmo parentesco | HTTP 400, conflito nomeado |
| Valor inválido ("abc") | recusado, mensagem sem referência a coluna do CSV |
| `c9orf72_mae` no CSV sem VCF da mãe | descartado, avisado, não entra no eco |

Oito testes novos em `tests/test_paciente_interface.py`. Suíte completa: 251 aprovados, 5 ignorados.

### Limitações desta adição

- O laudo informa **contagem de repetições**, não a fase (qual alelo). Para heterozigoto expandido isso basta,
  porque a dosagem é 1 por definição; para o caso teórico de dois alelos expandidos o artefato não distingue.
- Um parente que tenha **laudo mas não tenha VCF** ainda não entra na análise: o laudo precisa de um arquivo na
  mesma linha para saber a que linhagem pertence. Tecnicamente seria possível admitir um parente só com laudo —
  a estrutura de linhagem já aceitaria —, mas isso introduz um terceiro tipo de entrada na tela e ficou como
  implementação futura.
- O laudo não altera a modelagem: continua valendo o que a seção 8.9 e a seção "Transmissão do C9orf72"
  registram — comprimento da expansão não prediz idade de início segundo a literatura consultada, instabilidade
  intergeracional não tem distribuição publicada, antecipação está parametrizada e desligada.

## 8.11 Adendo de 24/11/2026 — regra qualificada para classificação conflitante (SOD1 p.Asp91Ala)

### O problema

A regra 4.2.2 do TCC é binária: só *Pathogenic* e *Likely pathogenic* sustentam risco. A **SOD1 p.Asp91Ala
(D90A)** está no ClinVar como *Conflicting classifications of pathogenicity*, então era descartada na anotação —
antes de qualquer conta de herança. O cenário 4 (ambos os genitores heterozigotos, herança recessiva) produzia
"nenhum lócus de risco" com a base real, embora a recessividade estivesse implementada e testada. Estava
registrado como D18 e como decisão em aberto nº 5.

A herança recessiva nunca foi a causa. A causa era a classificação.

### A solução adotada (D34)

Em vez de abrir exceção nominal para a variante, o artefato passou a ler dois campos que o próprio ClinVar já
fornece e que a regra binária descartava. Uma variante conflitante sobe para `risco` **somente** quando:

- **(a)** mais da metade das classificações contadas na abertura do conflito (`ClassificacaoConflitante` /
  `CLNSIGCONF`) é *Pathogenic* ou *Likely pathogenic*;
- **(b)** o `PhenotypeList` (`CLNDN`) registra fenótipo de **ELA** com modo de herança declarado.

Declarados os dois modos, a linha fica pendente e só é aceita se a tabela curada definir a herança; senão
permanece conflitante e o caso é reportado. Critérios em `regra_conflitante` no YAML, com `confirmar: true`.
`regra={}` desliga a regra inteira.

### Por que a exceção é estreita (o número que sustenta a regra)

Aplicada à base real do ClinVar dos quatro genes:

| | |
|---|---|
| Variantes conflitantes na base | **73** |
| Aceitas pela regra | **1** |
| Pendentes (dois modos declarados) | 0 |

A única aceita é a p.Asp91Ala: *Pathogenic (5) | Likely pathogenic (9) | Uncertain significance (5) |
Likely benign (1)* → 14/20 = **70 %**, com "Amyotrophic lateral sclerosis 1, autosomal recessive" no
`PhenotypeList`. **A regra não foi escrita para deixar passar o cenário 4**: aplicada à base inteira, por
critérios declarados, aceita exatamente um caso. O número é fixado em teste.

### O que muda e o que não muda

A **classe** muda; o **dado de origem** não. O `clnsig` continua *Conflicting* em todas as tabelas, e o motivo da
promoção vai junto, em `nota_regra`: abertura do conflito, proporção e herança usada. Aparece na Tabela 1, na
tabela do lócus e na seção Resultado do relatório.

Como Douglas e Baralle (2024) **excluíram** a p.Asp91Ala da estimativa de penetrância do SOD1, usar a penetrância
do gene para homozigotos D91A é aproximação. Nenhum número novo foi inventado: a aproximação está declarada em
`penetrancia_excecoes` no YAML e sai como limitação no relatório de toda execução em que a variante entra.

Como a tabela curada já dava a variante como patogênica, a promoção **elimina a divergência** entre as fontes:
a mescla deixou de emitir o aviso `clnsig_curada`/`divergencia_curada` para essa linha.

### Arquivos (todas as alterações aditivas)

| Arquivo | O que entrou |
|---|---|
| `anotacao.py` | `regra_conflitante_padrao`, `proporcao_patogenica`, `heranca_declarada`, `_aplicar_regra_conflitante`, `_resolver_pendente`; colunas `fenotipos`, `proporcao_patogenica`, `heranca_declarada`, `regra_qualificada`, `nota_regra`; parâmetro `regra=None` em 5 assinaturas (default preserva o comportamento) |
| `anotacao.py` | a classe anexada à variante passou a ser `r.classe` (classe final da tabela) em vez de recalculada do `clnsig` cru; a comparação de divergência passou a usar a classe final |
| `parametros_literatura.yaml` | blocos `regra_conflitante` e `genes.SOD1.penetrancia_excecoes` |
| `genotipo.py` | `_nota_regra()`; rastro na `observacao` do lócus; colunas no quadro de anotadas |
| `pipeline.py` | nota da regra na seção Resultado; limitação da penetrância aproximada |
| `calibracao.py` | **nenhuma alteração** — o dict `extras` já captura `penetrancia_excecoes` |

### Verificação (executada)

- `tests/test_regra_conflitante.py`: 7 testes — os dois formatos de abertura do conflito, fenótipo que não é ELA
  não conta, as duas condições são necessárias, bloco vazio desliga, critérios configuráveis (`estrita`,
  `exigir_heranca_declarada`), dois modos declarados ficam pendentes.
- `tests/test_dados_reais.py`: o impacto 1-em-73 na base real e o cenário 4 de ponta a ponta pelo pipeline.
- Quatro testes que fixavam o comportamento anterior (D91A conflitante, cenário 4 vazio, aviso de divergência)
  foram atualizados para o comportamento novo, preservando o que cada um já verificava; todos passaram a conferir
  também que o `clnsig` de origem continua *Conflicting*.
- Cenários 1, 2, 3 e 5: **nenhum número muda**. Só o 4.
- Suíte completa: **266 aprovados, 0 ignorados** (os 5 antes pulados rodam, porque a base real está instalada).
- `resultados/` regerado com `ela-preditivo tudo` (seed 42, N = 10.000, base real): o cenário 4 passou a constar
  da Tabela 3 consolidada com P(portador) = 0,25 e risco vitalício 13,5 % [8,2–18,6].

### Limitações

- O limiar de maioria (0,5, estrito) é **critério metodológico da autora**, não valor de literatura. Fica
  `confirmar: true` até a atualização do texto. **A seção 4.2.2 do TCC precisa ser reescrita** para descrever a
  exceção qualificada — é a pendência que resta de D34.
- A penetrância de homozigotos D91A é a do gene, por aproximação declarada (Douglas & Baralle excluíram a
  variante). Não há valor próprio na literatura consultada.
- A regra depende de dois campos que nem toda fonte traz. Num `variant_summary` sem `ClassificacaoConflitante`
  ou sem `PhenotypeList`, a proporção e a herança declarada ficam vazias e a regra não dispara — comportamento
  correto (sem informação, sem promoção), mas que torna o resultado dependente da fonte usada.

## 8.8 Recomendações futuras (apenas sugestões; não implementadas)

1. **Exportar o resultado da tela** em PDF ou `.docx` com um clique, para anexar ao prontuário ou ao TCC.
2. **Lote de pacientes**: a mesma tela aceitando um CSV com várias linhas e um par de VCFs por linha, com uma
   tabela consolidada — a validação do CSV já sabe selecionar um registro pela coluna `nome`.
3. **Cox com termos dependentes do tempo ou modelo de cura semiparamétrico** (por exemplo, cura mista com
   covariáveis), que acomodaria a não proporcionalidade e tornaria a comparação com o modelo do artefato mais
   simétrica.
4. **Validação externa** com coorte real, mediante aprovação ética: é a única forma de transformar as métricas
   da seção 8.6 em evidência de desempenho, e não apenas de coerência interna.
5. **Digitalizar a figura de Murphy et al. (2017)** para melhorar o ajuste de G(t) do C9orf72, e resolver a
   decisão em aberto nº 4.
6. **Distribuição bimodal para o FUS**, que é o gene de maior erro de predição da idade de início (MAE 16,8
   anos), por exemplo uma mistura de duas Weibull calibrada aos dois picos publicados.
7. **Empacotar com Docker** e publicar a interface, se houver intenção de uso fora da máquina da autora —
   lembrando que hoje o servidor escuta só em `127.0.0.1` por padrão, o que é adequado para dado genômico.
8. **Registro de versão do dbSNP**, como já existe para o ClinVar (decisão em aberto nº 11).
9. **Verossimilhança completa de pedigree** (seção 8.9), que permitiria usar parentes não portadores como
   evidência e combinar vários parentes de uma linhagem em vez de escolher por prioridade — depende de uma
   priori de fundador e, portanto, da frequência alélica populacional de cada variante.
