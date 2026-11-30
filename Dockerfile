# Imagem do ela_preditivo: sobe a interface de tela única e permite rodar os comandos da linha de comando
# sem instalar o Python nem as bibliotecas na máquina.
#
#   docker compose up --build        (na raiz do repositório; interface em http://127.0.0.1:8000)
FROM python:3.12-slim

# PYTENSOR_FLAGS: a imagem não traz compilador C++, e o PyTensor roda em modo Python, como na execução de
#   referência do README. `cxx=` apenas retira o aviso que ele repetiria a cada análise.
# MPLCONFIGDIR: o Matplotlib roda sem tela e precisa de uma pasta gravável para a sua configuração.
# ELA_PREDITIVO_RAIZ: pasta que contém `config/` e `data/`.
# ELA_DADOS_BRUTOS: pasta da base real do ClinVar, montada de fora (opcional).
ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1 \
    PYTENSOR_FLAGS="cxx=,base_compiledir=/tmp/pytensor" \
    MPLCONFIGDIR=/tmp/matplotlib \
    ELA_PREDITIVO_RAIZ=/app/ela_preditivo \
    ELA_DADOS_BRUTOS=/dados/base

# Usuário sem privilégios. `/dados/execucoes` guarda o que cada análise da interface grava (arquivos enviados,
# relatório, tabelas e figuras) e existe só dentro do contêiner; `/saida` é para montar uma pasta de fora.
RUN useradd --create-home --uid 1000 ela \
    && mkdir -p /dados/base /dados/execucoes /saida \
    && chown -R ela:ela /dados /saida

# `--chown`: os arquivos passam a ser do usuário do contêiner, e a leitura de `config/` e `data/` não depende
# das permissões que eles tinham na máquina onde a imagem foi construída.
WORKDIR /app
COPY --chown=ela:ela ela_preditivo/ /app/ela_preditivo/
RUN pip install "/app/ela_preditivo[interface]"
USER ela

EXPOSE 8000
HEALTHCHECK --interval=30s --timeout=5s --start-period=40s --retries=3 \
    CMD python -c "import urllib.request; urllib.request.urlopen('http://127.0.0.1:8000/', timeout=4)"

# Dentro do contêiner a interface escuta em todas as interfaces de rede; quem limita o acesso à própria
# máquina é a publicação da porta no docker-compose.yml.
CMD ["ela-preditivo", "interface", "--host", "0.0.0.0", "--porta", "8000", "--execucoes", "/dados/execucoes"]
