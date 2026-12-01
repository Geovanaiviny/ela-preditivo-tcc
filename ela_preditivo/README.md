# ela_preditivo — protótipo de apoio ao aconselhamento genético preditivo da ELA

Artefato computacional do TCC **"Desenvolvimento de Sistema Preditivo de Herança e Manifestação Clínica para Esclerose Lateral Amiotrófica (ELA) Baseado em Modelagem Estocástica e Redes Bayesianas"** (Geovana Íviny Santos Lima; orientação de Fabricio Carneiro Costa). Implementa, em Python, as três camadas descritas nas seções 3.3 e 4.3 a 4.6 do TCC e gera as tabelas e figuras da seção 5 (Resultados).

> **Aviso.** Instrumento experimental de apoio à decisão no aconselhamento genético preditivo da ELA, construído com dados sintéticos e parâmetros populacionais da literatura. Não constitui diagnóstico, não substitui o julgamento clínico e não deve ser usado isoladamente em decisões sobre pacientes. Nenhum dado genômico real é lido, armazenado ou distribuído por este repositório (Lei 13.709/2018, art. 5º, II; TCC, seção 3.4).

Versão 0.1.0 — 24 de outubro de 2026; revisão de 8 de novembro de 2026 (correções registradas em `../docs/04_decisoes.md`, D20 a D29). Documentos de apoio em `../docs/`: modelo matemático (02), registro de decisões (04), relação com o exemplo do orientador (06) e texto-base da seção 5 (07).

---

## 1. O que o artefato faz

Dado o VCF da mãe e o VCF do pai, o artefato responde às três perguntas do aconselhamento (TCC, 4.1), separando o que os modelos clássicos de herança misturam:

| Pergunta | Saída do artefato | Camada |
|---|---|---|
| Qual a probabilidade de o descendente **herdar** a variante de risco? | P(portador) por lócus, exata (CPT mendeliana) e simulada (Monte Carlo) | 2 |
| Qual a probabilidade de ele **manifestar** a doença ao longo da vida? | risco vitalício = P(portador) × penetrância, com intervalo de credibilidade de 95 % que propaga a incerteza publicada da penetrância | 2 |
| **Quando** a doença tende a se manifestar? | curvas F(t) e S(t) por idade, idade mediana e percentis de início, risco nos próximos 10/20 anos condicionado à idade atual sem sintomas e ao sexo | 3 |

Fluxo (TCC, 4.3 e 4.4):

```
VCF materno + VCF paterno
   │  camada 1 — ingestao.py · anotacao.py · genotipo.py
   │  PyVCF (pyvcf3): leitura; conferência da montagem GRCh38 no cabeçalho; filtro de qualidade (FILTER = PASS, DP ≥ 20, GQ ≥ 30; TCC 4.3); máscara GRCh38
   │  dos genes SOD1, C9orf72, TARDBP, FUS; decomposição multialélica e normalização REF/ALT; AC/AN/DB do INFO;
   │  anotação ClinVar real (dados_reais/) + tabela curada; expansão GGGGCC do C9orf72 pelo laudo laboratorial (--c9orf72-mae/pai);
   │  vetor de dosagem alélica 0/1/2 por lócus de risco (só Pathogenic/Likely pathogenic; sítio com genótipo não determinado
   │  num genitor descarta o lócus inteiro, TCC 4.3); indicadores de qualidade (TCC 4.2.3)
   ▼
Rede Bayesiana (PyMC) + Monte Carlo (N = 10.000 fecundações hipotéticas)
   │  camada 2 — rede_bayesiana.py · monte_carlo.py · exato.py · calibracao.py
   │  Dose materna/paterna → alelo transmitido → dose do descendente → portador (dominante/recessiva)
   │  → manifesta (π ~ Beta calibrada ao IC 95 % da literatura) → idade de início (Weibull por gene, deslocada pelo sexo)
   ▼
Análise de sobrevivência (Lifelines)
   │  camada 3 — sobrevivencia.py
   │  coorte sintética censurada aos 90 anos; Kaplan-Meier com IC; Weibull; modelo de cura mista S(t) = 1 − π(1 − e^{−(t/λ)^ρ});
   │  F(t) = P(C)·π·G(t) com banda de credibilidade; risco condicional à idade atual e atualização bayesiana de P(portador)
   ▼
Relatório (relatorio.py · pipeline.py · cli.py): tabelas CSV/Markdown, figuras PNG 300 dpi, relatório Markdown, metadados JSON
```

O exemplo enviado pelo orientador (`../exemplo_maquina_tcc_ela.py`) tem as mesmas três camadas; o que foi mantido, evoluído e corrigido está em `../docs/06_base_exemplo_professor.md`.

## 1.1 Delimitação da personalização (o que o artefato personaliza e o que não personaliza)

Esta seção delimita o alcance da palavra *personalizado* na pergunta-problema do TCC. Vale para o relatório de
cada execução (seção "Delimitação da personalização") e para a interface, que exibem este mesmo texto, vindo da
constante única `ela_preditivo.DELIMITACAO_PERSONALIZACAO`.

| O artefato personaliza por… | O artefato **não** usa |
|---|---|
| variantes de risco identificadas nos VCFs dos **dois genitores** | **histórico familiar de doença**: quem adoeceu, com que idade, em quantas gerações — não é coletado nem calculado |
| laudo de repetições GGGGCC do C9orf72 | **ancestralidade**: não é inferida nem usada; não há ajuste populacional |
| **sexo** do descendente (efeito documentado só para o C9orf72) | **interação entre genes**: os lóci são combinados sob independência |
| **avô, avó, tio ou tia** de uma linhagem, quando o genitor não tem VCF (seção 5.2) | **parente não portador** como evidência, e parentesco além de genitores, avós e tios |
| **idade atual** sem sintomas (condiciona o risco) | fatores modificadores, oligogenia, epistasia, mosaicismo, variantes de novo e faseamento |

Três pontos que o texto do TCC e a apresentação dos resultados precisam respeitar:

1. **Genótipo dos pais não é histórico familiar.** O artefato lê o genótipo dos dois genitores — informação
   genética da família —, mas não o histórico clínico da família. Dizer que ele "usa histórico familiar" seria
   atribuir-lhe uma capacidade que não está implementada.
2. **Ancestralidade não é avaliada.** As penetrâncias (DOUGLAS; BARALLE, 2024) e as curvas de idade de início
   vêm de coortes europeias e norte-americanas e são aplicadas igualmente a qualquer pessoa. Não há coortes
   brasileiras entre as fontes, e isso é uma limitação de validade externa, não um parâmetro ajustável.
3. **O que resta é uma personalização real, mas delimitada**: o resultado é específico do casal e do
   descendente informados, não um perfil familiar e ancestral completo.

O único ponto do artefato que toca a estrutura de gerações é o parâmetro de **antecipação** do C9orf72
(`genes.C9orf72.antecipacao` no YAML), que vem **desligado** e, portanto, hoje não participa de nenhum cálculo
(seção 9 e `src/ela_preditivo/repeticoes.py`).

## 2. Modelo probabilístico (resumo; detalhes em `../docs/02_modelo_matematico.md`)

Para cada lócus de risco g (um gene e uma variante), com dosagens parentais `d_m, d_f ∈ {0, 1, 2}` lidas dos VCFs:

- transmissão: `a_m ~ Bernoulli(d_m/2)`, `a_f ~ Bernoulli(d_f/2)`, dose do descendente `D = a_m + a_f`;
- portador: `C = 1[D ≥ 1]` (dominante) ou `C = 1[D = 2]` (recessiva, ex. SOD1 p.Asp91Ala);
- penetrância vitalícia `π ~ Beta(α, β)`, calibrada ao ponto e ao IC 95 % de Douglas & Baralle (2024): C9orf72 0,33 [0,209–0,532]; SOD1 0,54 [0,327–0,886]; TARDBP 0,38 [0,211–0,698]; FUS 0,19 [0,130–0,284];
- manifestação `M ~ Bernoulli(C · π)`; idade de início `T | M = 1 ~ Weibull(k, λ) + δ_sexo` (C9orf72: homens −1 ano, mulheres +1 ano; Goutman et al., 2022);
- cura mista: `F(t) = P(C) · π · G(t)`, `S(t) = 1 − F(t)`, `F(∞) = P(C)·π`;
- condicionamento ao descendente assintomático na idade a: `P(T ≤ t | T > a) = (F(t) − F(a)) / (1 − F(a))` e `P(C = 1 | assintomático em a) = q(1 − πG(a)) / (1 − qπG(a))`;
- vários lóci: independência, `P(qualquer) = 1 − ∏(1 − P_g)`.

Fórmulas exatas de referência: dominante `P(C) = 1 − (1 − d_m/2)(1 − d_f/2)`; recessiva `P(C) = (d_m/2)(d_f/2)`. O Monte Carlo é a amostragem preditiva a priori do DAG em PyMC (`pm.sample_prior_predictive`), com um amostrador NumPy de semântica idêntica usado nas execuções repetidas de estabilidade e como verificação cruzada.

## 3. Parâmetros e dados

| Fonte | Onde está | Observações |
|---|---|---|
| Penetrância, IC, herança, curvas de idade, efeito do sexo, limiares | `config/parametros_literatura.yaml` | cada valor tem `citacao` e `confirmar`; `confirmar: true` = provisório, a validar pela autora (hoje: curvas de idade de SOD1, TARDBP e FUS, à espera de Richard et al., 2026; pontos intermediários da curva de Murphy et al., 2017). A distribuição de início de cada gene aceita `pontos` (curva de Kaplan-Meier ou faixas etárias) ou `estatisticas` (`{media, dp}` ou `{mediana, iqr}`, resolvidas em forma fechada; `metodo_inicio` na Tabela 6) |
| Regiões dos genes (GRCh38) | `config/regioes_genes_grch38.yaml` | Ensembl REST, 24/10/2026, flanco de 5 kb |
| Variantes conhecidas (anotação) | `data/variantes_curadas.csv` | SOD1 p.Ala5Val (rs121912442, chr21:31659783 C>T), SOD1 p.Asp91Ala recessiva (rs80265967, chr21:31667290 A>C), TARDBP p.Met337Val (rs80356730, chr1:11022418 A>G), FUS p.Arg521Cys (rs121909668, chr16:31191418 C>T), expansão GGGGCC do C9orf72 (chr9:27573529–27573534), SOD1 rs17883296 benigna (exemplo do TCC). Coordenadas conferidas no dbSNP/ClinVar em 24/10/2026 |
| Subconjunto real do ClinVar/dbSNP (seção 4.2.2 do TCC) | `dados_reais/` na raiz do repositório (ignorada pelo git) ou `ELA_DADOS_BRUTOS` | `base_consolidada_ela.csv` (preferida), `clinvar_ela_4genes.csv`/`variant_summary.txt` ou `clinvar*.vcf`; encontrados automaticamente por `anotacao.tabela_anotacao()` e mesclados com a tabela curada (classificação do ClinVar prevalece; a curada contribui herança e a expansão do C9orf72). Sem eles o protótipo roda só com a tabela curada (`--so-tabela-curada`). `ela-preditivo atualizar-base` baixa a release mensal do ClinVar (quatro genes), registra release e sha256 em `dados_reais/versoes/` e compara com a release anterior; cada execução grava arquivo, release e sha256 da base em `metadados.json` |
| Cenários familiares | `data/sinteticos/` (gerados por `cenarios.py`, seed 2026) | VCF 4.2, GRCh38, uma amostra por arquivo, com ruído para exercitar filtros (benigna, não anotada, fora dos genes, baixa qualidade, multialélica) |

A expansão do C9orf72 **não é lida do VCF**: o fluxo de variantes curtas não a detecta e o TCC (4.2.1) a trata como parâmetro do laudo laboratorial. Informe o nº de repetições do maior alelo de cada genitor (`--c9orf72-mae 45`, `--c9orf72-pai 2 45` para os dois alelos). Limiar: ≥ 30 repetições patogênico, 24–29 intermediário (configurável). Um VCF no estilo ExpansionHunter (`ALT=<STRn>`, `REPCN`) ainda é lido como caminho secundário; se divergir do laudo, prevalece o laudo e a divergência fica no relatório.

### 3.1 Regra qualificada para classificação conflitante (TCC 4.2.2)

A regra 4.2.2 diz que só *Pathogenic* e *Likely pathogenic* sustentam risco; *VUS* e *Conflicting classifications
of pathogenicity* são contadas à parte (Quadro 15) e não sustentam. Isso derruba a **SOD1 p.Asp91Ala (D90A)**, que
o ClinVar classifica como conflitante e que a literatura de ELA trata como causadora em homozigose.

Em vez de abrir uma exceção para essa variante, o artefato lê a informação que o próprio ClinVar já fornece e que
a regra binária descartava. Uma variante conflitante sobe para a classe `risco` **somente** quando as duas
condições valem:

- **(a)** mais da metade das classificações contadas na abertura do conflito (`ClassificacaoConflitante` /
  `CLNSIGCONF`) é *Pathogenic* ou *Likely pathogenic*;
- **(b)** o `PhenotypeList` (`CLNDN`) registra um fenótipo de **ELA** com modo de herança declarado
  (*autosomal dominant* ou *autosomal recessive*).

Declarados os dois modos, a linha fica **pendente**: só é aceita se a tabela curada definir a herança; senão
permanece conflitante e o caso é reportado com aviso. Os critérios ficam em `regra_conflitante` no YAML, com
`confirmar: true` — o limiar de maioria é **escolha metodológica**, não valor de literatura. Bloco vazio
(`tabela_anotacao(..., regra={})`) desliga a regra.

**Quão estreita é a exceção.** Aplicada à base real inteira: **73 variantes conflitantes, 1 aceita** — a
p.Asp91Ala, com 14 de 20 classificações patogênicas ou provavelmente patogênicas (70 %) e herança recessiva
declarada no fenótipo de ELA. O número é fixado em teste (`test_impacto_da_regra_qualificada_na_base_real`).

A classe muda; o dado de origem não. O relatório mostra o `clnsig` original (*Conflicting*), a abertura do
conflito, a proporção e a herança usada, em `nota_regra` e na seção Resultado. Como Douglas e Baralle (2024)
excluíram a p.Asp91Ala da estimativa de penetrância do SOD1, usar a penetrância do gene para homozigotos D91A é
aproximação: ela está declarada em `penetrancia_excecoes` no YAML e sai como limitação no relatório de toda
execução em que a variante entra.

## 4. Instalação

Requisitos: Python 3.11 ou 3.12 (recomendado 3.12 via `uv`), acesso ao PyPI. Sem g++ o PyTensor roda em modo Python, correto e suficiente para este modelo.

```bash
cd <raiz do repositório>
uv venv --python 3.12 .venv
source .venv/bin/activate
uv pip install -e "./ela_preditivo[dev]"
export PYTENSOR_FLAGS=cxx=          # só se a máquina não tiver g++
python -c "import pymc, lifelines, vcf, Bio; print(pymc.__version__, lifelines.__version__)"   # 5.28.5 0.30.3
```

No Windows, com PowerShell, a partir da raiz do repositório:

```powershell
py -m venv .venv
.\.venv\Scripts\python.exe -m pip install --upgrade pip
.\.venv\Scripts\python.exe -m pip install -e ".\ela_preditivo[dev]"
.\.venv\Scripts\python.exe -m pytest -q ela_preditivo\tests
```

Chamar o `python.exe` pelo caminho completo evita a política de execução que costuma bloquear a ativação do ambiente. O aviso `g++ not available` é esperado e não impede a execução.

Dependências pinadas em `pyproject.toml`: pymc 5.28.5, lifelines 0.30.3 (versão citada no TCC), numpy 2.x, pandas 2.x, scipy, matplotlib, seaborn, pyvcf3 1.0.4 (fork mantido do PyVCF, `import vcf`), biopython, pyyaml; pytest para os testes.

> **Sem o subconjunto real do ClinVar.** `dados_reais/` fica fora do versionamento, então quem clona o repositório não a recebe. Sem ela o artefato continua funcionando, anotando apenas pela tabela curada (`data/variantes_curadas.csv`), e o relatório declara isso em "Qualidade dos dados". Cinco testes são pulados. O **cenário 4 produz os mesmos números nas duas fontes**: pela tabela curada, que classifica a SOD1 p.Asp91Ala como patogênica de herança recessiva; pela base real, pela **regra qualificada para classificação conflitante** (seção 3.1). Os números de `resultados/` neste repositório foram gerados **com** a base real. Para reproduzi-los, coloque `base_consolidada_ela.csv` em `dados_reais/` na raiz ou aponte `ELA_DADOS_BRUTOS` para a pasta que a contém.

## 5. Uso

```bash
# 1) gerar os VCFs sintéticos dos 5 cenários
ela-preditivo gerar-cenarios --saida ela_preditivo/data/sinteticos

# 2) executar um caso (as três camadas) e gravar relatório, tabelas e figuras
#    cenário 3: o C9orf72 entra pelo laudo de repetições da mãe (--c9orf72-mae); sem ele, só o SOD1 é considerado
ela-preditivo executar --vcf-mae ela_preditivo/data/sinteticos/cenario_3_mae.vcf \
                       --vcf-pai ela_preditivo/data/sinteticos/cenario_3_pai.vcf \
                       --c9orf72-mae 45 \
                       --sexo F --idade-atual 30 --n 10000 --seed 42 --motor pymc --saida resultados/cenario_3_F

# 3) avaliação transversal (estabilidade, tempo, coerência, calibração, sensibilidade)
ela-preditivo avaliar --dir-cenarios ela_preditivo/data/sinteticos --saida resultados/avaliacao --n 1000 10000 100000 --repeticoes 30

# 4) tudo de uma vez: cenários → 5 casos × 2 sexos → avaliação → índice resultados/README.md
ela-preditivo tudo --saida resultados --seed 42

# 5) atualizar a base ClinVar: baixa a release mensal (4 genes) para dados_reais/, registra a versão e compara com a anterior
ela-preditivo atualizar-base --baixar                      # ou --base dados_reais/clinvar_ela_4genes.vcf --release 2026-09-28; --listar mostra o registro

# 6) interface de tela única (envio do CSV do paciente + VCF da mãe + VCF do pai, resultados na mesma tela)
pip install -e "./ela_preditivo[interface]"                # o Flask é dependência opcional
ela-preditivo interface --porta 8000                       # abre em http://127.0.0.1:8000

# 7) validação estatística em coorte sintética de famílias com verdade conhecida
ela-preditivo validar --saida resultados/validacao --n 20000 --sexo F

# 8) modelo de Cox como comparação ao modelo de cura mista
ela-preditivo comparar-cox --vcf-mae ela_preditivo/data/sinteticos/cenario_3_mae.vcf \
                           --vcf-pai ela_preditivo/data/sinteticos/cenario_3_pai.vcf \
                           --c9orf72-mae 45 --saida resultados/cox
```

### 5.1 Interface de tela única

Uma única página recebe os três arquivos obrigatórios, valida, executa e mostra o resultado no mesmo lugar:

| Campo | Conteúdo | Validação |
|---|---|---|
| CSV do paciente | uma linha; colunas `sexo` e `idade_atual` obrigatórias; `nome`, `descricao` e `c9orf72_<parentesco>` opcionais | `paciente.ler_csv_paciente` (sexo ∈ {M, F}; idade ≥ 0 e ≤ horizonte; repetições inteiras, até dois alelos) |
| VCFs dos familiares | um ou mais arquivos GRCh38 com coluna de amostra, cada um com o **parentesco declarado** | `ingestao.ler_vcf` (montagem, filtro de qualidade, regiões, multialélicos) + `linhagem.resolver_fontes` |

Modelo do CSV em `data/paciente_exemplo.csv`, e também baixável pela própria tela. As colunas reaproveitam o
vocabulário já existente no projeto: `nome`, `descricao`, `c9orf72_mae` e `c9orf72_pai` são as mesmas de
`data/sinteticos/cenarios.csv`, e `sexo`/`idade_atual` são os parâmetros homônimos de `pipeline.executar`.
Nenhum formato novo foi inventado, e a contagem de repetições do C9orf72 continua vindo do laudo laboratorial
(TCC 4.2.1) — só muda de veículo, da linha de comando para a coluna do CSV.

A execução é bloqueada enquanto faltar qualquer um dos três arquivos ou enquanto algum for inválido, e os erros
aparecem listados na própria tela. O resultado traz as estimativas por lócus e combinada, a curva F(t) com banda
de credibilidade de 95 %, o risco condicional à idade informada, a qualidade dos arquivos, as figuras do
pipeline e a delimitação da personalização (seção 1.1). Todos os números vêm de `pipeline.executar`: a interface
é camada de interação, não um segundo fluxo de cálculo.

As figuras aparecem uma por linha, na largura da página, e o clique abre o PNG em tamanho real. No topo do
resultado há dois botões de download: o relatório em PDF, que repete o que a tela mostrou (dados, tabelas, figuras
e limitações), e a tabela de estimativas em CSV, a mesma Tabela 3 da execução, gravada com ponto e vírgula e
vírgula decimal para abrir direto em planilha. O PDF é montado com o Matplotlib, sem dependência nova.

### 5.2 Quando um genitor não tem VCF: avós e tios

No aconselhamento real o VCF dos dois genitores nem sempre existe — um deles pode ter falecido, ou só há
material de um avô, de uma avó, ou de um tio ou tia. A tela aceita **um ou mais VCFs**, cada um com o
parentesco declarado num seletor ao lado do arquivo (o parentesco não pode ser deduzido do arquivo e muda o
cálculo, por isso é sempre explícito). Na linha de comando, o equivalente é `--familiar PARENTESCO=ARQUIVO`,
repetível.

Parentescos aceitos: `mae`, `pai`, `avo_materna`, `avo_materno`, `avo_paterna`, `avo_paterno`, `tio_materno`,
`tio_paterno`.

**Como entra no modelo.** Em todo o núcleo a transmissão é uma única probabilidade de Bernoulli: o descendente
recebe o alelo de risco de cada linhagem com probabilidade τ. Com o genótipo do genitor conhecido, τ = dosagem/2
— é o que o artefato sempre fez. Sem ele, basta **marginalizar sobre o genótipo não observado do genitor**, e o
resultado continua sendo um único τ. A marginalização é **exata**, não aproximação: o descendente recebe
exatamente um alelo de cada linhagem e nenhuma outra variável do modelo depende do genótipo do genitor, logo
P(alelo) = E[dosagem do genitor]/2 (propriedade de Markov do pedigree).

| O que se tem daquela linhagem | E[dosagem do genitor] | τ |
|---|---|---|
| o próprio genitor, dosagem d | d | d/2 |
| um avô ou avó, dosagem d | d/2 | d/4 |
| avô e avó, dosagens d₁ e d₂ | (d₁+d₂)/2 | (d₁+d₂)/4 |
| tio ou tia portador, dosagem d ≥ 1 | d/2 | d/4 |
| nada | — | 0, com aviso |

Uma fórmula só cobre todas as linhas: **τ = (D/2) · f**, com D = soma das dosagens das fontes daquela linhagem
e f = 1 para o genitor, 1/2 para a geração dos avós. Tio ou tia portador cai na mesma conta que um avô: se o
tio carrega a variante e ela foi herdada, um dos avós é portador obrigatório, o genitor é portador com
probabilidade 1/2 e transmite com probabilidade 1/2 — τ = 1/4, igual a um avô heterozigoto.

**Prioridade dentro de uma linhagem**: o próprio genitor; senão avô e/ou avó; senão tio ou tia portador; senão
τ = 0 com aviso. Quando o genitor tem VCF, os parentes daquela linhagem **não acrescentam nada** e ficam
registrados como não utilizados — é a propriedade de Markov, não descuido.

**O que não é feito, e por quê** (Tabela 15 do relatório):

- **tio ou tia não portador não é usado como evidência**: exigiria uma priori sobre o genótipo dos avós e, com
  ela, a frequência alélica populacional da variante, desconhecida ou ausente da base para variantes
  patogênicas raras de ELA; arbitrá-la mudaria o resultado sem fundamento;
- **verossimilhança completa de pedigree** (peeling de Elston-Stewart, todos os parentes como evidência
  simultânea) fica como trabalho futuro;
- **irmãos, primos, bisavós e consanguinidade** não são modelados, e **variante de novo** não é considerada;
- o avô ou avó cujo VCF não foi enviado é tratado como **não portador** — hipótese usual para variante rara e
  conservadora, porque não infla o risco.

Com `--familiar`, o relatório ganha a Tabela 14 (reconstrução de cada linhagem, com a conta de τ por lócus) e a
Tabela 15 (hipóteses e limites), além da seção "Linhagens materna e paterna". Sem `--familiar`, nada disso é
gravado e o caminho clássico mãe + pai permanece idêntico.

### 5.2.1 Laudo de repetições do C9orf72

A expansão GGGGCC do C9orf72 **não aparece no VCF** de variantes curtas: ela é medida por exame separado
(Repeat-Primed PCR / Southern blot). Por isso o número de repetições é informado à parte, de duas formas
equivalentes:

- **Na tela:** campo `C9orf72: repetições` ao lado de cada arquivo enviado, na própria linha do parente.
- **No CSV:** coluna `c9orf72_<parentesco>` (ex.: `c9orf72_mae`, `c9orf72_avo_materna`).

Se os dois informarem o mesmo parentesco com números diferentes, a análise é recusada com mensagem de conflito —
o sistema não decide sozinho qual vale. Se nenhum laudo for informado, a análise segue, mas com aviso explícito
de que o C9orf72 ficou de fora. Um laudo informado para um parentesco cujo VCF não foi enviado é descartado e o
descarte é avisado, porque não há linhagem a que associá-lo.

Limiares usados (`config/parametros_literatura.yaml`): ≥ 30 repetições = expansão patogênica;
24–29 = alelo intermediário, registrado e sinalizado, não tratado como patogênico.

### 5.3 Referência visual

A referência visual é a interface descrita na seção 6 do artigo do orientador (COSTA, F. C. *Predição de
desempenho de alunos de graduação em disciplinas de programação*. CESAR School, 2022) — abas de etapa, campos
de upload tracejados com rótulo descritivo, botão primário azul, tabela de resultados com etiquetas coloridas e
cartão de síntese. O backend em Flask é o que aquele artigo documenta; o frontend é HTML/CSS/JS próprio, sem
etapa de build e sem dependência de rede, para não introduzir Node num artefato que é Python puro.

Opções de `executar`: `--motor {pymc,numpy}` (o outro motor roda sempre como verificação cruzada), `--config` (YAML alternativo), `--tabela-variantes` (CSV de anotação alternativo), `--horizonte` (padrão 90 anos), `--sem-figuras`. A pasta de saída é limpa das saídas de uma execução anterior antes de gravar (só os nomes que o próprio artefato produz; outros arquivos ficam). Toda saída grava `metadados.json` com seed, N, versões, caminhos, release e sha256 da base ClinVar, lóci descartados e a limpeza feita, para reprodução.

Uso como biblioteca:

```python
from ela_preditivo import pipeline
r = pipeline.executar("mae.vcf", "pai.vcf", "saida/", sexo="M", idade_atual=40, n=10_000, seed=42)
r["resumo"]        # DataFrame por lócus: P(portador), penetrância, risco vitalício, IC 95 %, idade de início
r["combinado"]     # dicionário com o risco combinado (qualquer lócus)
r["curvas"]        # F(t), S(t), h(t) e bandas por unidade
```

### 5.4 Com Docker

Para subir a interface sem instalar o Python nem as bibliotecas, na raiz do repositório:

```bash
docker compose up --build        # interface em http://127.0.0.1:8000; a primeira construção leva alguns minutos
docker compose down              # encerra e apaga o contêiner, junto com os arquivos enviados pela tela
```

- Os arquivos de exemplo para enviar pela tela estão em `ela_preditivo/data/sinteticos/`: para cada cenário, o VCF da mãe, o do pai e o CSV do paciente (`cenario_N_mae.vcf`, `cenario_N_pai.vcf` e `cenario_N_paciente.csv`). Os casos de genitor sem exame estão em `ela_preditivo/data/sinteticos_parentes/`.
- Base real do ClinVar (opcional): coloque `base_consolidada_ela.csv` em `dados_reais/`, na raiz, antes de subir. Sem ela a anotação usa só a tabela curada, que cobre os cinco cenários. Se a análise responder "Permission denied" para o arquivo da base, suba com `ELA_USUARIO=root docker compose up --build`.
- Outra porta: `ELA_PORTA=8080 docker compose up --build`. A porta é publicada só na própria máquina.
- Linha de comando no contêiner: `docker compose run --rm ela ela-preditivo executar --vcf-mae /app/ela_preditivo/data/sinteticos/cenario_3_mae.vcf --vcf-pai /app/ela_preditivo/data/sinteticos/cenario_3_pai.vcf --c9orf72-mae 45 --sexo F --idade-atual 30 --saida /saida/cenario_3_F`.

## 6. Saídas

Por execução (`executar`):

| Arquivo | Conteúdo |
|---|---|
| `relatorio.md` | texto com aviso legal, entrada, resultado por lócus e combinado, verificações e limitações; incorpora as tabelas e figuras |
| `tabelas/tabela_01_variantes_anotadas` | variantes aprovadas no filtro, por genitor, com classe (risco, VUS, conflitante, benigna, não anotada), CLNSIG, estrelas, herança |
| `tabelas/tabela_01b_vetor_dosagem` | dosagens 0/1/2 por lócus de risco e P(portador) exata; lócus com genótipo não determinado num genitor aparece marcado como descartado, com a dosagem desconhecida vazia e o motivo em `observacao`, sem entrar no cálculo (TCC 4.3) |
| `tabelas/tabela_02_aderencia` | exato vs PyMC vs NumPy, erro padrão, desvio em EPs, qui-quadrado do genótipo |
| `tabelas/tabela_03_risco_vitalicio` | P(portador), penetrância (média e IC), risco vitalício (IC de credibilidade 95 %; no combinado, percentil dos sorteios de π, o mesmo cálculo da Figura 4), idade de início (mediana, p10, p90), combinado |
| `tabelas/tabela_04_risco_condicional` (+ `04b` Kaplan-Meier) | por idade atual (0 a 70): P(portador \| assintomático), risco em 10 e 20 anos, vitalício residual |
| `tabelas/tabela_07_recuperacao_lifelines` | parâmetros π, λ, ρ recuperados pelo modelo de cura mista |
| `tabelas/tabela_10_kaplan_meier` | S(t) com IC em 40–80 anos, mediana ("não atingida" sob cura mista), idade em que 90 % do risco já ocorreu |
| `figuras/figura_01_dag.png` | Rede Bayesiana |
| `figuras/figura_04_risco_temporal.png` | F(t) e S(t) com banda de credibilidade e Kaplan-Meier sobreposto |
| `figuras/figura_05_idade_inicio.png` | histograma da idade de início por lócus (por sexo em `tudo`) |
| `figuras/figura_06_aderencia.png` | barras exato vs Monte Carlo |
| `figuras/figura_08_hazard.png` | h(t) com a faixa 60–75 anos (pico de incidência populacional, só referência; comparada apenas com o pico do risco combinado) |
| `curvas.csv`, `variantes_ingeridas_anotadas.csv`, `metadados.json` | dados brutos e proveniência |

Execução com laudo do C9orf72 (`executar --c9orf72-mae/pai`), além do acima: Tabela 11 (alelos GGGGCC por
genitor, com classe pelo limiar), Tabela 12 (transmissão alelo a alelo, com a conferência de equivalência com a
fórmula de dosagem) e Tabela 13 (o que a modelagem por repetições sustenta e o que não sustenta).

Validação estatística (`validar`): Tabelas V1 (Brier Score com IPCW), V2 (curva de calibração por Kaplan-Meier),
V3 (C-index de Harrell e AUC dependente do tempo em 10 e 20 anos, em desenho de landmark), V4 (MAE da idade de
início por gene), V5 e V5b (cobertura dos intervalos de 95 %), V6 (divergência KS e Wasserstein entre curvas
estimadas e teóricas), V7 (robustez a falsos positivos e negativos) e V8 (tornado); Figuras V1 a V5.

Comparação com Cox (`comparar-cox`): Tabelas C1 (coeficientes e razões de risco), C2 (teste de riscos
proporcionais por resíduos de Schoenfeld), C3 (comparação por estrato genotípico contra a curva teórica) e C4
(quadro de diferenças entre as abordagens); Figura C1.

Avaliação (`avaliar`): Tabela 5 (estabilidade por N × 30 sementes vs erro padrão teórico), Tabela 6 (calibração das priors), Tabela 7 (coerência das curvas, com o pico de h(t) por lócus e do risco combinado; a faixa 60–75 anos só é comparada com o combinado, como referência), Tabela 8 (tempos PyMC × NumPy), Tabela 9 (sensibilidade: literatura × exemplo do orientador × C9orf72 de coorte familiar); Figuras 2 (priors), 3 (G(t) ajustadas vs literatura) e 7 (DP vs N, log-log).

Todas as legendas saem no padrão "Tabela N — ... / Figura N — ...; Fonte: elaborado pela autora (2026)". Números em tabelas usam ponto decimal (padrão do CSV); o texto do TCC pode converter para vírgula.

## 7. Cenários e resultados

Execução definitiva em 24/10/2026 (`ela-preditivo tudo --saida resultados --seed 42`): 5 cenários × 2 sexos com N = 10.000, avaliação com N ∈ {1.000, 10.000, 100.000} × 30 sementes; 5 min 22 s no total. Índice completo em `../resultados/README.md`; relatório de cada caso em `../resultados/cenarios/cenario_<n>_<sexo>/relatorio.md`; avaliação em `../resultados/avaliacao/relatorio.md`.

> **Nota de 13/11/2026.** Os números desta seção vêm de `resultados/`, regenerado em 13/11/2026 com o código atual (`ela-preditivo tudo --saida resultados --seed 42 --n 10000 --idade-atual 30`, 837 s numa máquina sem g++) e com a calibração de G(t) pelas estatísticas publicadas (D30). As medianas de idade de início mudaram em relação às execuções anteriores: SOD1 50,9, C9orf72 58,3, TARDBP 58,3 e FUS 46,7 anos. As probabilidades de transmissão e os riscos vitalícios não mudaram, porque a penetrância é a mesma.

### 7.1 Os cinco cenários (Tabela 3 consolidada)

| Cenário (TCC, 4.5) | Lócus de risco | P(portador) | Risco vitalício [IC 95 %] | Idade mediana de início, anos (F / M) |
|---|---|---|---|---|
| 1. Pai heterozigoto SOD1 p.Ala5Val × mãe selvagem | SOD1 A4V | 0,50 | 26,9 % [16,3–37,2] | 50,9 |
| 2. Mãe com expansão C9orf72 (45 repetições) × pai selvagem | C9orf72 | 0,50 | 16,6 % [10,2–23,7] | 59,3 / 57,3 |
| 3. Pai het. SOD1 p.Ala5Val × mãe com expansão C9orf72 (exemplo literal do TCC) | SOD1 A4V | 0,50 | 26,9 % [16,3–37,2] | 50,9 |
| | C9orf72 | 0,50 | 16,6 % [10,2–23,7] | 59,3 / 57,3 |
| | qualquer lócus | 0,75 | 39,1 % [28,8–48,6] | 52,8 / 52,2 (primeiro início) |
| 4. Ambos os pais het. SOD1 p.Asp91Ala (recessiva) | SOD1 D91A | 0,25 | 13,5 % [8,2–18,6] | 50,9 |
| 5. Pai het. TARDBP p.Met337Val × mãe het. FUS p.Arg521Cys | TARDBP M337V | 0,50 | 19,2 % [10,5–28,7] | 58,3 |
| | FUS R521C | 0,50 | 9,6 % [6,3–13,3] | 46,7 |
| | qualquer lócus | 0,75 | 26,9 % [18,5–35,9] | 55,8 (primeiro início) |

O que os números mostram:

- **Transmissão ≠ manifestação.** Nos cenários dominantes a probabilidade de herdar é sempre 50 %, mas o risco de adoecer vai de 9,6 % (FUS) a 26,9 % (SOD1), porque a penetrância é incompleta e varia por gene (TCC, 4.1). O intervalo de credibilidade carrega a incerteza publicada da penetrância até o resultado final.
- **Herança recessiva** (cenário 4): só o homozigoto está em risco, P(portador) cai para 25 % e o risco vitalício para 13,5 %, mesmo com os dois pais portadores. A variante (SOD1 p.Asp91Ala) é conflitante no ClinVar e entra pela regra qualificada da seção 3.1, com a aproximação de penetrância declarada no relatório.
- **Dois genes na família** (cenário 3): 75 % de chance de herdar pelo menos uma variante e 39,1 % de manifestar, sob independência entre lóci.
- **Sexo**: no C9orf72 o descendente masculino manifesta 2 anos antes (57,3 vs 59,3 anos); nos demais genes não há evidência no TCC e o efeito é nulo por construção.
- **Idade atual sem sintomas** (cenário 3, descendente feminina): aos 40 anos o risco nos próximos 20 anos é 23,5 % e o vitalício residual 35,0 %; aos 60 anos caem para 14,8 % e 14,9 %; a probabilidade de portar SOD1 p.Ala5Val, dado assintomático aos 60, cai de 50 % para 36,3 % (atualização bayesiana).
- **Kaplan-Meier** (cenário 3): a mediana de sobrevivência "não é atingida" em nenhum lócus, assinatura do modelo de cura mista (risco vitalício < 50 %); 90 % do risco do SOD1 já ocorreu aos 65 anos e o do C9orf72 aos 70.

### 7.2 Verificações (TCC, 4.5)

| Critério | Resultado |
|---|---|
| Aderência teórica (Tabela 2) | maior desvio entre Monte Carlo e valor exato nos 10 casos: 1,39 erros padrão (limite usual 4); qui-quadrado do genótipo sem rejeição; PyMC e NumPy concordam |
| Estabilidade numérica (Tabela 5, Figura 7) | razão DP observado / EP teórico média de 1,04 nos 5 cenários; no cenário 3 o DP de P(manifestação) cai de 0,0146 (N = 1.000) para 0,0054 (10.000) e 0,0017 (100.000), inclinação −½ em log-log |
| Coerência das curvas (Tabelas 7 e 10, Figura 4) | risco vitalício por Kaplan-Meier difere de P(C)·π em no máximo 0,006; mediana de início da Weibull da Lifelines difere da exata em até 1,2 ano; o modelo de cura mista recupera π com erro ≤ 3 % (ex.: SOD1 0,526–0,537 vs 0,539; FUS 0,194 vs 0,192), λ e ρ dentro de 4 %; pico de h(t): C9orf72 62 anos, SOD1 53, TARDBP 57, FUS 43,5 (início mais precoce, curvas provisórias); a faixa de incidência populacional 60–75 anos (Feldman et al., 2022) é comparada só com o pico do risco combinado, como referência, e não aprova nem reprova variantes |
| Tempo (Tabela 8) | NumPy: 0,007 s para N = 100.000; PyMC: 0,20 s (1.000), 1,7 s (10.000), 16,4 s (100.000) em modo Python sem g++; caso completo com figuras ≈ 4 s |
| Sensibilidade (Tabela 9, cenário 3) | risco combinado de 39,1 % com a literatura, 61,5 % com os parâmetros do exemplo do orientador (penetrância 0,90/0,60) e 59,8 % com C9orf72 de coorte familiar (π = 0,90): a escolha da penetrância domina o resultado |

## 8. Verificações que o artefato faz de si mesmo (TCC, 4.5)

| Critério do TCC | Como é verificado | Onde |
|---|---|---|
| Aderência teórica | P(portador) e P(manifesta) simuladas vs fórmulas exatas, em erros padrão; qui-quadrado das frequências de D ∈ {0,1,2} vs CPT; PyMC vs NumPy | Tabela 2, Figura 6, testes `test_nucleo_estocastico.py` |
| Estabilidade numérica | 30 execuções por N ∈ {1e3, 1e4, 1e5}; DP entre execuções vs √(p(1−p)/N); inclinação −½ em log-log | Tabela 5, Figura 7 |
| Coerência das curvas | F(∞) = P(C)·π vs Kaplan-Meier; mediana exata vs Weibull da Lifelines; cura mista recupera π, λ, ρ; pico de h(t) por lócus e do risco combinado (faixa 60–75 só como referência para o combinado) | Tabelas 7 e 10, Figura 4 |
| Tempo de processamento | por motor e por N | Tabela 8 |
| Sensibilidade | literatura × parâmetros do exemplo do orientador × C9orf72 familiar (π = 0,9) | Tabela 9 |

## 9. Estrutura do código

```
ela_preditivo/
  pyproject.toml  README.md
  config/parametros_literatura.yaml  config/regioes_genes_grch38.yaml
  data/variantes_curadas.csv  data/sinteticos/
  src/ela_preditivo/
    __init__.py        versão, caminhos, GENES, AVISO_LEGAL
    ingestao.py        ler_vcf, carregar_regioes, contar_repeticoes, resumo_ingestao          (camada 1)
    anotacao.py        anotar, classificar_clnsig, estrelas_de_revstat, carregadores ClinVar/dbSNP
    genotipo.py        vetor_dosagem, perfil_variantes
    calibracao.py      ajustar_beta, ajustar_weibull/lognormal (pontos), weibull_de_momentos/quantis (estatísticas), carregar_parametros (YAML → priors)
    exato.py           cpt_segregacao, prob_portador, DistribuicaoInicio, f_acumulada, risco_condicional, hazard
    monte_carlo.py     Locus, ResultadoSimulacao, simular_numpy, repetir, condicionar_idade   (camada 2)
    rede_bayesiana.py  construir_modelo (PyMC), simular_pymc, descrever_dag
    sobrevivencia.py   coorte_sintetica, ajustar_km, MisturaCuraWeibullFitter, curvas_analiticas, tabela_risco_condicional (camada 3)
    avaliacao.py       aderencia, estabilidade, tempos, coerencia, sensibilidade
    relatorio.py       figuras 1 a 8, salvar_tabela, escrever_relatorio, escrever_metadados
    atualizacao.py     baixar_clinvar, registrar_versao, comparar_versoes, atualizar (versões da base ClinVar)
    pipeline.py        executar, avaliar, tudo, validar, comparar_cox (limpam a pasta de saída no início)
    cli.py             ela-preditivo {gerar-cenarios | executar | avaliar | tudo | atualizar-base | interface | validar | comparar-cox}
    paciente.py        ler_csv_paciente: CSV cadastral do descendente (sexo, idade atual, laudo do C9orf72)
    linhagem.py        linhagens materna e paterna reconstruídas de avô, avó, tio ou tia quando falta o genitor
    validacao.py       calibração (Brier, curva), discriminação (C-index, AUC(t)), MAE por gene, cobertura dos
                       intervalos, divergência KS/Wasserstein, robustez a FP/FN e tornado
    cox.py             CoxPHFitter na coorte sintética e comparação com o modelo de cura mista
    repeticoes.py      transmissão do C9orf72 alelo a alelo, limiar de expansão e antecipação (desligada)
    interface/         app.py (Flask) + templates/index.html + static/ — tela única, dependência opcional
  tests/               248 testes (pytest)
```

## 10. Dicionário de dados (colunas principais)

| Tabela / DataFrame | Coluna | Significado |
|---|---|---|
| variantes ingeridas (`ingestao.ler_vcf`) | `cromossomo, posicao, ref, alt, indice_alt, n_alt` | coordenada GRCh38 sem prefixo "chr"; um registro por ALT após decomposição |
| | `tipo` | snv, indel, repeticao, simbolica |
| | `gt, dosagem` | genótipo e nº de cópias do ALT (0/1/2) |
| | `repeticoes` | cópias do motivo GGGGCC (ALT `<STRn>`, FORMAT REPCN ou contagem) — caminho secundário; o laudo entra em `vetor_dosagem` |
| | `posicao_vcf, ref_vcf, alt_vcf, normalizada` | representação original e se foi normalizada (prefixo/sufixo comuns removidos) |
| | `ac, an, no_dbsnp, montagem` | INFO AC (por ALT), AN e flag DB; montagem identificada no cabeçalho (GRCh38/GRCh37/desconhecida) |
| | `aprovado, motivo_reprovacao` | fora_das_regioes, genotipo_ausente, filtro_nao_pass, dp_baixo, gq_baixo |
| anotadas (`anotacao.anotar`) | `classe` | risco (P/LP), vus (significado incerto, inclusive VUS-high), conflitante (classificações conflitantes ou mistura de patogênico e benigno), benigna, nao_anotada, intermediaria/normal (repetições) |
| | `clnsig, estrelas, revstat, n_submissores, conflito, heranca, allele_id, freq_alfa, fonte_anotacao` | classificação ClinVar, estrelas, estado de revisão, nº de submissores, classificações conflitantes, herança (tabela curada), AlleleID, frequência ALFA, fonte e chave usadas no cruzamento (`clinvar_base_consolidada:posicao_alelos`, `tabela_curada:rs`, `rs_ambiguo:n_alelos`) |
| vetor de dosagem | `fonte` | `vcf`, `laudo` ou `laudo+vcf` (origem da dosagem do lócus) |
| vetor de dosagem (`genotipo.vetor_dosagem`) | `dosagem_mae, dosagem_pai, heranca, p_portador_exato, descartado, observacao` | entrada do nó inicial da Rede Bayesiana; `descartado = True` quando um genitor tem o sítio com genótipo não determinado (dosagem vazia, motivo em `observacao`; o lócus não entra no cálculo, TCC 4.3) |
| resumo (`ResultadoSimulacao.resumo`) | `p_portador_exato/mc, ep_portador` | transmissão exata, simulada e erro padrão |
| | `penetrancia_media/q025/q975` | prior Beta: média e IC 95 % |
| | `p_manifesta_exato/mc/q025/q975` | risco vitalício e intervalo de credibilidade |
| | `idade_mediana_exata/mc, idade_p10/p90_mc` | idade de início entre os que manifestam |
| curvas (`sobrevivencia.curvas_analiticas`) | `t, F, S, h, F_q025, F_mediana, F_q975` | curvas por unidade (lócus ou "qualquer lócus") |
| risco condicional | `idade_atual, p_portador_condicional, risco_10_anos, risco_20_anos, risco_vitalicio (+q025/q975)` | Tabela 4 |
| `metadados.json` | `base_anotacao (arquivo_base_real, release_base_real, sha256_base_real), loci_descartados, saida_limpa` | proveniência: versão da base usada, lóci descartados por genótipo indeterminado e o que foi apagado da pasta antes de gravar |

## 11. Testes

```bash
pytest -q ela_preditivo/tests        # 248 testes (243 passam, 5 só rodam com dados_reais/ presente), ~85 s
```

Cobrem: CPT e fórmulas exatas; calibração (Beta reproduz ponto e limite inferior do IC; Weibull recupera parâmetros conhecidos e a mediana de 58 anos de Murphy); geração e leitura dos VCFs (normalização de cromossomo, regiões, multialélicos, expansão, filtros); anotação (classes, estrelas, cruzamento por posição e por rs, limiar de repetições, carregador de `variant_summary`); vetor de dosagem nos 5 cenários; aderência PyMC ≈ NumPy ≈ exato; recessividade; reprodutibilidade por seed; efeito do sexo; condicionamento por idade; Lifelines (censura, KM = F(∞), cura mista recupera π, λ, ρ; risco condicional KM ≈ analítico); pipeline e CLI de ponta a ponta; regras do artefato vindas do texto do TCC e da robustez do pipeline (`test_regras_do_artefato.py`: genótipo indeterminado, classe conflitante, estatísticas em forma fechada, N pequeno sem ajuste da Lifelines, DataFrame como tabela curada, limpeza da pasta, limiares do TCC 4.3, faixa 60–75 só no combinado, banda combinada, VUS-high e valores mistos, laudo sem linha de repetição, fileDate fixo); atualização de bases (`test_atualizacao.py`: registro, comparação entre releases, download filtrado a partir de um arquivo local e CLI).

Acrescentados com as melhorias desta revisão: `test_paciente_interface.py` (leitura e validação do CSV do
paciente, bloqueio da execução sem os três arquivos, recusa de CSV e VCF inválidos, execução completa devolvendo
os mesmos números do pipeline, curvas monótonas dentro da banda, figuras servidas só por nome conhecido);
`test_validacao.py` (estimadores com censura conferidos contra casos de resposta conhecida — Brier sem censura,
AUC = Mann-Whitney, C-index perfeito e aleatório, correção do viés pelo IPCW —, calibração, cobertura,
divergência, robustez e tornado); `test_cox.py` (coorte de regressão idêntica à de `sobrevivencia`, direção e
ordem dos efeitos, rejeição de riscos proporcionais, superioridade da cura mista frente à curva teórica,
incapacidade estrutural do Cox de representar risco zero); `test_repeticoes.py` (equivalência da transmissão
alelo a alelo com a fórmula de dosagem em nove configurações, rastreio do alelo intermediário, antecipação
desligada por padrão e preservação dos números do artefato); `test_linhagem.py` (τ generaliza a CPT sem mudar o
caso conhecido, prioridade entre parentes, delegação idêntica a `vetor_dosagem` com mãe e pai, τ correto para
avô, avó e tio, herança recessiva, e a marginalização conferida contra uma simulação direta de duas gerações
avós → genitor → descendente).

## 12. Limitações e pontos a confirmar pela autora

1. **Curvas de idade de SOD1, TARDBP e FUS são placeholders** (`confirmar: true`) até a autora transcrever as faixas etárias de Richard et al. (2026). Os pontos intermediários da curva do C9orf72 (45 e 70 anos) foram lidos aproximadamente da figura de Murphy et al. (2017) e devem ser digitalizados. O YAML já aceita, no lugar dos pontos, as estatísticas publicadas — média e desvio padrão (Berdyński et al., 2022) ou mediana e IQR (McFarlane et al., 2025) — resolvidas em forma fechada; adotá-las é decisão da autora (`../docs/04_decisoes.md`, decisão em aberto nº 8).
2. **Prior Beta vs IC publicado**: os IC de Douglas & Baralle são simétricos em escala logarítmica; a Beta reproduz o ponto (mediana) e o limite inferior, mas subestima o limite superior (SOD1: 0,74 vs 0,886). O erro é reportado na Tabela 6; `calibracao_beta.peso_ponto: 0` no YAML inverte a prioridade (reproduz o IC e desloca a mediana).
3. **Penetrância do C9orf72**: nível populacional de Douglas & Baralle (0,33); a curva de Murphy (coortes familiares, quase completa aos 80 anos) entra só como forma etária. A Tabela 9 mostra o efeito de usar π = 0,9.
4. **Independência entre lóci** e ausência de fatores modificadores, oligogenia, mosaicismo, variantes de novo e faseamento. Ver a seção 1.1 para a delimitação completa do que é e do que não é personalizado (em particular: sem ancestralidade e sem histórico familiar de doença).
5. **Efeito do sexo** documentado apenas para o C9orf72 (2 anos).
6. **Populações de referência** europeias/norte-americanas (TCC, Quadro 6); ausência de coortes brasileiras.
7. **Dados sintéticos**: o filtro de qualidade e a anotação foram exercitados com ruído controlado; o desempenho com arquivos VCF grandes (requisito não funcional) ainda não foi medido.
8. **C9orf72 por número de repetições**: a transmissão passou a ser modelada alelo a alelo, conservando a contagem, e o alelo intermediário (24–29) passou a ser rastreado e informado — mas sem risco atribuído, porque não há penetrância publicada para essa faixa. A idade de início **não** é modelada em função do tamanho da repetição (a literatura é contraditória e a medida no sangue não prediz o início) e a instabilidade intergeracional **não** é modelada quantitativamente (não há distribuição publicada do incremento por transmissão). A antecipação está parametrizada com a magnitude de VAN MOSSEVELDE et al. (2017) e vem **desligada**, com as ressalvas dos próprios autores registradas. Detalhes em `src/ela_preditivo/repeticoes.py` e na Tabela 13.
9. **Validação estatística em dados sintéticos**: a coorte de validação é gerada pelo mesmo modelo que faz a predição, então calibração e cobertura medem a implementação e a propagação da incerteza, não validade externa.
10. **Ferramentas citadas no TCC**: Biopython não lê VCF (aqui normaliza o motivo de repetição); PyVCF é usado pela distribuição mantida `pyvcf3`. Sugere-se ajustar o texto das seções 3.3 e 4.4.D, e revisar a nomenclatura de F(t) e da função de risco instantâneo no texto do TCC.

## 13. Trabalhos futuros

Versionamento do dbSNP e execução periódica automática de `atualizar-base` (o ClinVar já tem download, registro de versão e comparação entre releases, `atualizacao.py`); validação externa com dados de coortes (mediante aprovação ética); modelo oligogênico; fatores modificadores (idade dos pais, ancestralidade); interface clínica interativa; empacotamento com Docker.

## 14. Referências principais (ver lista completa no TCC)

Douglas & Baralle (2024) *J Med Genet* 61:294–297; Murphy et al. (2017) *Sci Rep* 7:2116; Feldman et al. (2022) *Lancet* 400:1363–1380; Goutman et al. (2022) *Lancet Neurol* 21:480–493; Richard et al. (2026) *Genes* 17(5):576; Danecek et al. (2011) *Bioinformatics* 27:2156–2158; Landrum et al. (2018) *NAR* 46:D1062–D1067; Sherry et al. (2001) *NAR* 29:308–311; Pearl (1988); Koller & Friedman (2009); Metropolis & Ulam (1949); Davidson-Pilon (2026) Lifelines 0.30.3; PyMC Development Team (2026); Chapman et al. (2000) CRISP-DM; Hevner et al. (2004); Peffers et al. (2007); Berdyński et al. (2022) *SOD1 mutations associated with ALS: analysis of variant severity* (média e desvio padrão da idade de início; a confirmar pela autora); McFarlane et al. (2025) *ALS & FTD* 26(sup. 1):41–49, DOI 10.1080/21678421.2025.2450805 (mediana e IQR; a confirmar pela autora).
