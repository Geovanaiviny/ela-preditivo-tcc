"""Leitura e validação do CSV cadastral do paciente (descendente) para a interface de tela única.

Motivação (direcionamento do orientador, item "interface interativa"): a tela recebe três arquivos — o CSV do
paciente, o VCF da mãe e o VCF do pai. Os VCFs já têm leitura, filtro e validação em `ingestao.ler_vcf`; este
módulo cobre a única entrada que ainda não existia em arquivo: os dados cadastrais do descendente.

**Nenhum formato novo foi inventado.** As colunas reaproveitam o vocabulário já estabelecido no projeto:

- `nome`, `descricao`, `c9orf72_mae`, `c9orf72_pai` são as mesmas colunas de `data/sinteticos/cenarios.csv`,
  escritas por `cenarios.gerar_cenarios`;
- `sexo` e `idade_atual` são os parâmetros homônimos de `pipeline.executar` e da CLI (`--sexo`, `--idade-atual`),
  com as mesmas restrições (sexo ∈ {M, F}; idade em anos, não negativa e dentro do horizonte).

A contagem de repetições do C9orf72 continua sendo um dado de **laudo laboratorial** (TCC 4.2.1), não lido do VCF;
aqui ela apenas muda de veículo: em vez de `--c9orf72-mae 45` na linha de comando, vem na coluna `c9orf72_mae` do
CSV. A interpretação do valor é delegada a `genotipo.interpretar_laudo_c9orf72`, a mesma usada pela CLI.

Como o CSV costuma ser preparado em planilha no Windows, a leitura aceita UTF-8 (com ou sem BOM) e Latin-1,
separador `,` ou `;` e vírgula decimal — sem alterar o significado de nenhum campo.
"""

from __future__ import annotations

import csv
import io
import math
from dataclasses import dataclass, field
from pathlib import Path

import pandas as pd

from .genotipo import interpretar_laudo_c9orf72

# Colunas que precisam existir no cabeçalho (o valor pode vir vazio = "não informado").
COLUNAS_OBRIGATORIAS = ("sexo", "idade_atual")
# Parentescos aceitos para o laudo do C9orf72, um por coluna `c9orf72_<parentesco>`. Os nomes são os mesmos de
# `linhagem.PARENTESCOS`, para que o CSV e a interface falem a mesma língua. Repetido aqui como tupla literal
# para não criar dependência circular entre os módulos.
PARENTESCOS_LAUDO = (
    "mae",
    "pai",
    "avo_materna",
    "avo_materno",
    "avo_paterna",
    "avo_paterno",
    "tio_materno",
    "tio_paterno",
)
COLUNAS_LAUDO = tuple(f"c9orf72_{p}" for p in PARENTESCOS_LAUDO)
# Colunas reconhecidas e opcionais; as demais são ignoradas e listadas em `colunas_ignoradas`.
COLUNAS_OPCIONAIS = ("nome", "descricao") + COLUNAS_LAUDO
COLUNAS = COLUNAS_OBRIGATORIAS + COLUNAS_OPCIONAIS

SEXOS = ("M", "F")  # mesmos valores de `cli.py` (--sexo choices) e de `parametros.genes[...].delta_sexo`

MODELO_CSV = (
    "nome,descricao,sexo,idade_atual,c9orf72_mae,c9orf72_pai\n"
    "descendente,caso de aconselhamento,F,30,,\n"
    "\n"
    "# Colunas obrigatorias: sexo (M ou F) e idade_atual (anos). Opcionais: nome, descricao e o laudo de\n"
    "# repeticoes GGGGCC do C9orf72 de cada parente que tiver, numa coluna por parentesco:\n"
    "# c9orf72_mae, c9orf72_pai, c9orf72_avo_materna, c9orf72_avo_materno, c9orf72_avo_paterna,\n"
    "# c9orf72_avo_paterno, c9orf72_tio_materno, c9orf72_tio_paterno.\n"
    "# Apague estas linhas de comentario antes de enviar: o arquivo deve ter o cabecalho e uma linha de dados.\n"
)


class ErroCSVPaciente(ValueError):
    """CSV do paciente recusado. `problemas` traz uma mensagem por inconsistência encontrada."""

    def __init__(self, problemas: list[str]):
        self.problemas = list(problemas)
        super().__init__("; ".join(self.problemas))


@dataclass
class DadosPaciente:
    """Dados cadastrais do descendente lidos do CSV, já validados."""

    sexo: str | None = None
    idade_atual: float | None = None
    nome: str = ""
    descricao: str = ""
    c9orf72: dict[str, int | tuple[int, ...]] = field(default_factory=dict)
    colunas_ignoradas: list[str] = field(default_factory=list)
    avisos: list[str] = field(default_factory=list)

    @property
    def c9orf72_mae(self):
        return self.c9orf72.get("mae")

    @property
    def c9orf72_pai(self):
        return self.c9orf72.get("pai")

    @property
    def laudo_c9orf72(self) -> dict | None:
        """No formato que `pipeline.executar(laudo_c9orf72=...)` espera, chaveado por parentesco.

        No caminho clássico só as chaves "mae" e "pai" são usadas (`genotipo.vetor_dosagem` ignora as demais);
        com familiares, cada parente recebe o laudo da sua própria coluna.
        """
        return dict(self.c9orf72) or None

    def kwargs_pipeline(self) -> dict:
        """Argumentos de `pipeline.executar` que vêm do CSV (os VCFs e a pasta de saída vêm à parte)."""
        return {
            "sexo": self.sexo,
            "idade_atual": self.idade_atual,
            "laudo_c9orf72": self.laudo_c9orf72,
            "rotulo": self.descricao or self.nome or "",
        }

    def resumo(self) -> dict:
        """Eco dos dados aceitos, para a interface confirmar ao usuário o que foi lido."""

        def _rep(v):
            if v is None:
                return "não informado"
            return " / ".join(str(x) for x in v) if isinstance(v, tuple) else str(v)

        base = {
            "nome": self.nome or "—",
            "descricao": self.descricao or "—",
            "sexo": self.sexo or "não informado",
            "idade_atual": "não informada" if self.idade_atual is None else f"{self.idade_atual:g}",
        }
        if self.c9orf72:
            base["laudo_c9orf72"] = "; ".join(f"{k}: {_rep(v)}" for k, v in self.c9orf72.items())
        else:
            base["laudo_c9orf72"] = "não informado"
        return base


def _decodificar(bruto: bytes) -> str:
    for codec in ("utf-8-sig", "utf-8", "latin-1"):
        try:
            return bruto.decode(codec)
        except UnicodeDecodeError:
            continue
    raise ErroCSVPaciente(["não foi possível decodificar o arquivo como texto (UTF-8 ou Latin-1)"])


def _separador(texto: str) -> str:
    cabecalho = texto.splitlines()[0] if texto.splitlines() else ""
    try:
        return csv.Sniffer().sniff(cabecalho, delimiters=",;\t").delimiter
    except csv.Error:
        return ";" if cabecalho.count(";") > cabecalho.count(",") else ","


def _texto(valor) -> str:
    if valor is None or (isinstance(valor, float) and math.isnan(valor)):
        return ""
    return str(valor).strip()


def _ler_sexo(valor, problemas: list[str]) -> str | None:
    t = _texto(valor).upper()
    if not t:
        return None
    t = {"MASCULINO": "M", "FEMININO": "F"}.get(t, t)
    if t not in SEXOS:
        problemas.append(f"coluna 'sexo': {_texto(valor)!r} não é um valor aceito (use M ou F, ou deixe em branco)")
        return None
    return t


def _ler_idade(valor, horizonte: float, problemas: list[str]) -> float | None:
    t = _texto(valor).replace(",", ".")
    if not t:
        return None
    try:
        idade = float(t)
    except ValueError:
        problemas.append(f"coluna 'idade_atual': {_texto(valor)!r} não é um número de anos")
        return None
    if not math.isfinite(idade) or idade < 0:
        problemas.append(f"coluna 'idade_atual': {idade:g} não é uma idade válida (precisa ser >= 0)")
        return None
    if idade > horizonte:
        problemas.append(
            f"coluna 'idade_atual': {idade:g} anos ultrapassa o horizonte de {horizonte:g} anos usado pelo modelo"
        )
        return None
    return idade


def _ler_repeticoes(valor, lado: str, problemas: list[str]) -> int | tuple[int, ...] | None:
    """Repetições GGGGCC do laudo: vazio, um inteiro (maior alelo) ou dois separados por espaço, '/', '|' ou ';'."""
    t = _texto(valor)
    if not t:
        return None
    pecas = [p for p in t.replace("/", " ").replace("|", " ").replace(";", " ").split() if p]
    try:
        alelos = [int(p) for p in pecas]
    except ValueError:
        problemas.append(
            f"coluna 'c9orf72_{lado}': {t!r} não é uma contagem de repetições "
            "(use um inteiro, ou dois separados por espaço para os dois alelos)"
        )
        return None
    if not alelos:
        return None
    if len(alelos) > 2:
        problemas.append(f"coluna 'c9orf72_{lado}': {len(alelos)} valores informados; um lócus tem no máximo 2 alelos")
        return None
    if any(a < 0 for a in alelos):
        problemas.append(f"coluna 'c9orf72_{lado}': contagem de repetições negativa ({t!r})")
        return None
    valor_final = alelos[0] if len(alelos) == 1 else tuple(alelos)
    # mesma interpretação usada pela CLI; levanta se o formato não for aceito pelo núcleo
    interpretar_laudo_c9orf72(valor_final)
    return valor_final


def interpretar_repeticoes(valor, rotulo: str = "C9orf72"):
    """Interpreta um valor de laudo de repetições digitado fora do CSV (ex.: na interface).

    Usa exatamente a mesma validação da coluna `c9orf72_<parentesco>` do CSV, para que os dois caminhos de
    entrada aceitem e recusem as mesmas coisas. Devolve None, um inteiro ou um par; levanta `ErroCSVPaciente`.
    """
    problemas: list[str] = []
    v = _ler_repeticoes(valor, rotulo, problemas)
    if problemas:
        # a mensagem base fala em "coluna do CSV"; aqui o valor foi digitado fora dele
        raise ErroCSVPaciente(
            [p.replace(f"coluna 'c9orf72_{rotulo}'", f"repetições do C9orf72 ({rotulo})") for p in problemas]
        )
    return v


def ler_csv_paciente(origem, horizonte: float = 90.0, nome_registro: str | None = None) -> DadosPaciente:
    """Lê o CSV cadastral do paciente e devolve `DadosPaciente` validado.

    `origem`: caminho, objeto `bytes`/`str` com o conteúdo, ou arquivo aberto em modo binário (o upload da interface).
    `horizonte`: horizonte do modelo, para recusar idade fora da faixa (vem de `parametros.horizonte_anos`).
    `nome_registro`: quando o CSV tem mais de uma linha, escolhe a linha cuja coluna `nome` casa com este valor.

    Levanta `ErroCSVPaciente` com todas as inconsistências encontradas, para que a tela possa listá-las de uma vez.
    """
    if isinstance(origem, Path) or (isinstance(origem, str) and "\n" not in origem and len(origem) < 4096):
        caminho = Path(origem)
        if not caminho.exists():
            raise ErroCSVPaciente([f"arquivo não encontrado: {origem}"])
        bruto = caminho.read_bytes()
    elif isinstance(origem, bytes):
        bruto = origem
    elif isinstance(origem, str):
        bruto = origem.encode("utf-8")
    elif hasattr(origem, "read"):
        bruto = origem.read()
        if isinstance(bruto, str):
            bruto = bruto.encode("utf-8")
    else:
        raise ErroCSVPaciente([f"origem não suportada para o CSV do paciente: {type(origem).__name__}"])

    if not bruto.strip():
        raise ErroCSVPaciente(["o arquivo CSV está vazio"])

    texto = _decodificar(bruto)
    # Linhas em branco e linhas de comentário (que começam com #) são descartadas: o modelo baixado pela tela
    # traz instruções comentadas, e é comum anotar o arquivo na planilha antes de enviar.
    texto = "\n".join(l for l in texto.splitlines() if l.strip() and not l.lstrip().startswith("#"))
    if not texto.strip():
        raise ErroCSVPaciente(["o arquivo CSV não tem nenhuma linha de dados (só comentários ou linhas em branco)"])
    sep = _separador(texto)
    try:
        df = pd.read_csv(io.StringIO(texto), sep=sep, dtype=str, keep_default_na=False)
    except Exception as exc:  # pandas levanta várias classes para CSV malformado
        raise ErroCSVPaciente([f"não foi possível interpretar o arquivo como CSV: {exc}"]) from exc

    df.columns = [str(c).strip().lower().replace(" ", "_") for c in df.columns]
    problemas: list[str] = []
    faltando = [c for c in COLUNAS_OBRIGATORIAS if c not in df.columns]
    if faltando:
        problemas.append(
            "colunas obrigatórias ausentes no cabeçalho: "
            + ", ".join(faltando)
            + f". Cabeçalho esperado: {','.join(COLUNAS)}"
        )
        raise ErroCSVPaciente(problemas)

    if df.empty:
        raise ErroCSVPaciente(["o CSV tem cabeçalho mas nenhuma linha de dados"])

    if len(df) > 1:
        if nome_registro and "nome" in df.columns:
            sel = df[df["nome"].astype(str).str.strip() == str(nome_registro).strip()]
            if sel.empty:
                nomes = ", ".join(sorted(df["nome"].astype(str).str.strip().unique()))
                raise ErroCSVPaciente([f"nenhuma linha com nome = {nome_registro!r}; nomes disponíveis: {nomes}"])
            df = sel
        else:
            raise ErroCSVPaciente(
                [
                    f"o CSV tem {len(df)} linhas de dados; a análise é individual e espera uma única linha "
                    "(ou informe qual registro usar pela coluna 'nome')"
                ]
            )

    linha = df.iloc[0]
    laudos = {}
    for parentesco in PARENTESCOS_LAUDO:
        v = _ler_repeticoes(linha.get(f"c9orf72_{parentesco}"), parentesco, problemas)
        if v is not None:
            laudos[parentesco] = v
    dados = DadosPaciente(
        sexo=_ler_sexo(linha.get("sexo"), problemas),
        idade_atual=_ler_idade(linha.get("idade_atual"), horizonte, problemas),
        nome=_texto(linha.get("nome")),
        descricao=_texto(linha.get("descricao")),
        c9orf72=laudos,
        colunas_ignoradas=[c for c in df.columns if c not in COLUNAS],
    )
    if problemas:
        raise ErroCSVPaciente(problemas)
    if dados.sexo is None:
        dados.avisos.append(
            "sexo não informado: o deslocamento por sexo na idade de início (documentado só para o C9orf72) não é aplicado"
        )
    if dados.idade_atual is None:
        dados.avisos.append(
            "idade atual não informada: o risco condicional a um descendente assintomático não é calculado"
        )
    if dados.colunas_ignoradas:
        dados.avisos.append("colunas não reconhecidas, ignoradas: " + ", ".join(dados.colunas_ignoradas))
    return dados
