"""Relatório em PDF de uma análise feita pela interface.

O PDF repete, na mesma ordem, o que a tela de resultado mostrou: é montado a partir da resposta que a tela recebeu
(`resposta.json`, gravada pelo servidor) e das figuras que `pipeline.executar` deixou na pasta da execução. Nada é
recalculado aqui.

A montagem usa só o Matplotlib, que já é dependência do pacote. As páginas são objetos `Figure` criados
diretamente, sem `pyplot` e sem mexer em configuração global, para não interferir nas figuras que o pipeline
desenha no mesmo processo. Todo texto é desenhado com `parse_math=False`: um `$` no nome ou na descrição do
paciente não é lido como fórmula.
"""

from __future__ import annotations

import math
import os
import uuid
from decimal import ROUND_HALF_UP, Decimal
from pathlib import Path

import numpy as np
from matplotlib.backends.backend_pdf import PdfPages
from matplotlib.figure import Figure
from matplotlib.font_manager import FontProperties
from matplotlib.image import imread
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
from matplotlib.textpath import TextToPath

# Página A4 em pontos, com a origem no canto superior esquerdo (o cursor `y` cresce para baixo).
LARGURA, ALTURA, MARGEM = 595.28, 841.89, 51.0
UTIL = LARGURA - 2 * MARGEM
FONTE = "DejaVu Sans"  # a mesma das figuras; cobre os acentos e os símbolos usados (τ, ≥, —)
COR_TEXTO, COR_FRACA, COR_LINHA = "#1f1f1f", "#666666", "#cccccc"
COR_CABECALHO, COR_DESTAQUE, COR_AVISO = "#eeeeee", "#eef4fb", "#fff8e1"

# Figuras que a tela mostra, com as mesmas legendas, na mesma ordem.
LEGENDAS_FIGURAS = {
    "figura_04_risco_temporal.png": "Figura 4 — F(t) e S(t) com banda de credibilidade e Kaplan-Meier sobreposto",
    "figura_08_hazard.png": "Figura 8 — função de risco instantâneo h(t)",
    "figura_05_idade_inicio.png": "Figura 5 — distribuição simulada da idade de início",
    "figura_01_dag.png": "Figura 1 — Rede Bayesiana (DAG) do modelo",
}
# Seções do relatório técnico reproduzidas no fim do PDF.
SECOES_DO_RELATORIO = ("Resultado", "Limitações desta execução")


# ---------------------------------------------------------------------------
# Números no formato da tela
# ---------------------------------------------------------------------------
def _valido(x) -> float | None:
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def _fixo(v: float, casas: int) -> str:
    """Casas decimais fixas com vírgula. Arredonda a metade para cima, como o `toFixed` do navegador, para que o
    PDF e a tela mostrem o mesmo número (6,25 vira 6,3 nos dois)."""
    q = Decimal(v).quantize(Decimal(1).scaleb(-casas), rounding=ROUND_HALF_UP)
    return f"{q:.{casas}f}".replace(".", ",")


def _num(x, casas: int = 1) -> str:
    v = _valido(x)
    return "—" if v is None else _fixo(v, casas)


def _pct(x, casas: int = 1) -> str:
    v = _valido(x)
    return "—" if v is None else _fixo(100.0 * v, casas) + "%"


def _milhar(n) -> str:
    return f"{int(n):,}".replace(",", ".")


# ---------------------------------------------------------------------------
# Conteúdo: funções puras, sem desenho
# ---------------------------------------------------------------------------
def _secoes_md(md: str) -> dict[str, str]:
    """Texto de cada seção `## título` do relatório técnico, sem as marcas de negrito e de código."""
    secoes: dict[str, list[str]] = {}
    atual = None
    for linha in (md or "").splitlines():
        if linha.startswith("## "):
            atual = linha[3:].strip()
            secoes[atual] = []
        elif atual is not None:
            secoes[atual].append(linha.replace("**", "").replace("`", ""))
    return {titulo: "\n".join(linhas).strip() for titulo, linhas in secoes.items()}


def _linhas_loci(dados: dict) -> list[list[str]]:
    """Linhas da tabela de estimativas por lócus, com a linha combinada no fim, como na tela."""
    linhas = []
    for l in dados.get("loci") or []:
        idade = l.get("idade_mediana_exata")
        linhas.append(
            [
                str(l.get("variante", "")),
                str(l.get("heranca", "")),
                f"{l.get('dosagem_mae', '')} / {l.get('dosagem_pai', '')}",
                _pct(l.get("p_portador_exato")),
                _pct(l.get("penetrancia_media")),
                f"{_pct(l.get('p_manifesta_exato'))}\n{_pct(l.get('p_manifesta_q025'))}–{_pct(l.get('p_manifesta_q975'))}",
                _num(idade if _valido(idade) is not None else l.get("idade_mediana_mc")),
            ]
        )
    c = dados.get("combinado") or {}
    linhas.append(
        [
            "Qualquer lócus (combinado)",
            "combinado",
            "—",
            _pct(c.get("p_portador_qualquer_exato")),
            "—",
            f"{_pct(c.get('p_manifesta_qualquer_exato'))}\n"
            f"{_pct(c.get('p_manifesta_qualquer_q025'))}–{_pct(c.get('p_manifesta_qualquer_q975'))}",
            _num(c.get("idade_mediana_primeiro_inicio")),
        ]
    )
    return linhas


def _linhas_condicional(dados: dict) -> list[list[str]]:
    def faixa(l, chave):
        return f"{_pct(l.get(chave))}\n({_pct(l.get(chave + '_q025'))}–{_pct(l.get(chave + '_q975'))})"

    return [
        [
            str(l.get("unidade", "")),
            _pct(l.get("p_portador_condicional")),
            faixa(l, "risco_10_anos"),
            faixa(l, "risco_20_anos"),
            _pct(l.get("risco_vitalicio")),
        ]
        for l in dados.get("condicional") or []
    ]


def _linhas_qualidade(dados: dict) -> list[list[str]]:
    origem = {
        ("mae" if l.get("linhagem") == "materna" else "pai"): l.get("origem") for l in dados.get("linhagens") or []
    }
    linhas = []
    for lado, q in (dados.get("qualidade") or {}).items():
        nome = "materna" if lado == "mae" else "paterna"
        linhas.append(
            [
                f"{nome} ({origem[lado]})" if origem.get(lado) else nome,
                str(q.get("registros", "")),
                f"{q.get('aprovados', '')} ({_pct(q.get('taxa_aprovacao'), 0)})",
                str(q.get("anotadas", "")),
                str(q.get("montagem", "")) + ("" if q.get("montagem_coerente") else " (não conferida)"),
            ]
        )
    return linhas


def _situacao_da_linhagem(l: dict) -> str:
    if l.get("reconstruida"):
        return "reconstruída a partir de parente"
    return "sem dados" if l.get("origem") == "sem informação" else "genitor com VCF"


def _notas_loci(dados: dict) -> str:
    nota = (
        "Probabilidade de transmissão, penetrância e risco vitalício por lócus, com intervalo de credibilidade de "
        "95%. Idade mediana de início em anos, entre os que manifestam."
    )
    if any(l.get("reconstruida") for l in dados.get("linhagens") or []):
        nota += (
            " Na linhagem reconstruída a partir de parente, a dosagem indicada é a dos parentes que a sustentam, e "
            "a transmissão usa a probabilidade τ daquela linhagem."
        )
    return nota


# ---------------------------------------------------------------------------
# Medida e quebra de texto
# ---------------------------------------------------------------------------
class _Medidor:
    """Largura do texto em pontos, medida na própria fonte, sem precisar de uma figura."""

    def __init__(self):
        self._caminho, self._fontes, self._larguras = TextToPath(), {}, {}

    def fonte(self, tamanho: float, negrito: bool = False) -> FontProperties:
        chave = (tamanho, negrito)
        if chave not in self._fontes:
            self._fontes[chave] = FontProperties(family=FONTE, size=tamanho, weight="bold" if negrito else "normal")
        return self._fontes[chave]

    def largura(self, texto: str, tamanho: float, negrito: bool = False) -> float:
        chave = (texto, tamanho, negrito)
        if chave not in self._larguras:
            fonte = self.fonte(tamanho, negrito)
            self._larguras[chave] = self._caminho.get_text_width_height_descent(texto, fonte, ismath=False)[0]
        return self._larguras[chave]


def _quebrar(texto, largura: float, tamanho: float, medidor: _Medidor, negrito: bool = False) -> list[str]:
    """Quebra por palavra na largura dada. `\\n` força a quebra, e a palavra maior que a coluna (um identificador
    longo de variante, por exemplo) é partida por caractere. Nenhum caractere visível se perde."""
    linhas = []
    for paragrafo in str(texto).split("\n"):
        atual = ""
        for palavra in paragrafo.split():
            while medidor.largura(palavra, tamanho, negrito) > largura and len(palavra) > 1:
                corte = len(palavra) - 1
                while corte > 1 and medidor.largura(palavra[:corte], tamanho, negrito) > largura:
                    corte -= 1
                if atual:
                    linhas.append(atual)
                    atual = ""
                linhas.append(palavra[:corte])
                palavra = palavra[corte:]
            tentativa = palavra if not atual else f"{atual} {palavra}"
            if medidor.largura(tentativa, tamanho, negrito) <= largura:
                atual = tentativa
            else:
                linhas.append(atual)
                atual = palavra
        linhas.append(atual)
    return linhas


# ---------------------------------------------------------------------------
# Desenho das páginas
# ---------------------------------------------------------------------------
class _Documento:
    """Páginas A4 com um cursor vertical. Cada elemento confere o espaço antes de ser desenhado e abre uma página
    nova quando não cabe."""

    ENTRELINHA = 1.42

    def __init__(self, pdf: PdfPages, rodape: str):
        self.pdf, self.rodape, self.medidor = pdf, rodape, _Medidor()
        self.pagina, self.fig, self.y = 0, None, MARGEM
        self.nova_pagina()

    # -- página ------------------------------------------------------------
    def nova_pagina(self) -> None:
        self._fechar_pagina()
        self.fig = Figure(figsize=(LARGURA / 72, ALTURA / 72))
        self.pagina += 1
        self.y = MARGEM

    def _fechar_pagina(self) -> None:
        if self.fig is None:
            return
        base = ALTURA - 30
        self._linha(MARGEM, base - 10, LARGURA - MARGEM)
        self._texto(MARGEM, base, self.rodape, 7.5, cor=COR_FRACA)
        self._texto(LARGURA - MARGEM, base, str(self.pagina), 7.5, cor=COR_FRACA, alinhamento="right")
        self.pdf.savefig(self.fig, dpi=200)
        self.fig = None

    def fechar(self) -> None:
        self._fechar_pagina()

    def garantir(self, altura: float) -> None:
        if self.y + altura > ALTURA - MARGEM - 8:
            self.nova_pagina()

    def espaco(self, altura: float) -> None:
        self.y += altura

    # -- primitivas (coordenadas em pontos a partir do topo) ----------------
    def _texto(self, x, linha_de_base, s, tamanho, negrito=False, cor=COR_TEXTO, alinhamento="left") -> None:
        self.fig.text(
            x / LARGURA,
            1 - linha_de_base / ALTURA,
            s,
            fontproperties=self.medidor.fonte(tamanho, negrito),
            color=cor,
            ha=alinhamento,
            va="baseline",
            parse_math=False,
        )

    def _retangulo(self, x, y, largura, altura, cor) -> None:
        self.fig.add_artist(
            Rectangle(
                (x / LARGURA, 1 - (y + altura) / ALTURA),
                largura / LARGURA,
                altura / ALTURA,
                transform=self.fig.transFigure,
                facecolor=cor,
                edgecolor="none",
                zorder=0,
            )
        )

    def _linha(self, x1, y, x2, cor=COR_LINHA) -> None:
        self.fig.add_artist(
            Line2D(
                [x1 / LARGURA, x2 / LARGURA],
                [1 - y / ALTURA] * 2,
                transform=self.fig.transFigure,
                color=cor,
                linewidth=0.5,
            )
        )

    # -- elementos ----------------------------------------------------------
    def titulo(self, s: str, tamanho: float = 12.5, reserva: float = 46) -> None:
        """Título de seção. `reserva` é o espaço mínimo que precisa sobrar abaixo, para o título não ficar sozinho
        no fim da página."""
        self.espaco(8)
        linhas = _quebrar(s, UTIL, tamanho, self.medidor, True)
        self.garantir(len(linhas) * tamanho * self.ENTRELINHA + reserva)
        for linha in linhas:
            self._texto(MARGEM, self.y + tamanho, linha, tamanho, negrito=True)
            self.y += tamanho * self.ENTRELINHA
        self.espaco(3)

    def paragrafo(self, s, tamanho=9.5, cor=COR_TEXTO, negrito=False, recuo=0.0, depois=5.0) -> None:
        for linha in _quebrar(s, UTIL - recuo, tamanho, self.medidor, negrito):
            self.garantir(tamanho * self.ENTRELINHA)
            self._texto(MARGEM + recuo, self.y + tamanho, linha, tamanho, negrito=negrito, cor=cor)
            self.y += tamanho * self.ENTRELINHA
        self.espaco(depois)

    def lista(self, itens, tamanho=9.0) -> None:
        for item in itens:
            for i, linha in enumerate(_quebrar(item, UTIL - 12, tamanho, self.medidor)):
                self.garantir(tamanho * self.ENTRELINHA)
                if i == 0:
                    self._texto(MARGEM + 1, self.y + tamanho, "•", tamanho)
                self._texto(MARGEM + 12, self.y + tamanho, linha, tamanho)
                self.y += tamanho * self.ENTRELINHA
            self.espaco(2.5)
        self.espaco(3)

    def campos(self, pares, largura_do_rotulo=150.0, tamanho=9.5) -> None:
        """Pares rótulo/valor, um por linha, com o valor quebrado na coluna da direita."""
        for rotulo, valor in pares:
            linhas = _quebrar(valor, UTIL - largura_do_rotulo, tamanho, self.medidor)
            self.garantir(tamanho * self.ENTRELINHA)
            self._texto(MARGEM, self.y + tamanho, rotulo, tamanho - 1, cor=COR_FRACA)
            for linha in linhas:
                self.garantir(tamanho * self.ENTRELINHA)
                self._texto(MARGEM + largura_do_rotulo, self.y + tamanho, linha, tamanho)
                self.y += tamanho * self.ENTRELINHA
            self.espaco(1.5)
        self.espaco(4)

    def caixa(self, s: str, cor: str, tamanho: float = 8.5) -> None:
        """Parágrafo sobre fundo colorido (o aviso legal)."""
        linhas = _quebrar(s, UTIL - 16, tamanho, self.medidor)
        altura = len(linhas) * tamanho * self.ENTRELINHA + 12
        self.garantir(altura)
        self._retangulo(MARGEM, self.y, UTIL, altura, cor)
        y = self.y + 6
        for linha in linhas:
            self._texto(MARGEM + 8, y + tamanho, linha, tamanho)
            y += tamanho * self.ENTRELINHA
        self.y += altura + 8

    def tabela(self, cabecalho, linhas, fracoes, a_direita=(), destacar_ultima=False, tamanho=8.2) -> None:
        """Tabela em grade manual: as células quebram dentro da coluna, a linha tem a altura da célula mais alta e
        o cabeçalho é repetido quando a tabela continua em outra página."""
        larguras = [f * UTIL for f in fracoes]
        esquerdas = [MARGEM + sum(larguras[:i]) for i in range(len(larguras))]
        passo, folga = tamanho * self.ENTRELINHA, 4.0

        def desenhar(celulas, negrito, fundo):
            quebradas = [
                _quebrar(c, larguras[i] - 2 * folga, tamanho, self.medidor, negrito) for i, c in enumerate(celulas)
            ]
            altura = max(len(q) for q in quebradas) * passo + 2 * folga
            if fundo:
                self._retangulo(MARGEM, self.y, UTIL, altura, fundo)
            for i, q in enumerate(quebradas):
                direita = i in a_direita
                x = esquerdas[i] + (larguras[i] - folga if direita else folga)
                for j, linha in enumerate(q):
                    self._texto(
                        x,
                        self.y + folga + tamanho + j * passo,
                        linha,
                        tamanho,
                        negrito=negrito,
                        alinhamento="right" if direita else "left",
                    )
            self.y += altura
            self._linha(MARGEM, self.y, MARGEM + UTIL)

        def altura_de(celulas, negrito):
            return (
                max(
                    len(_quebrar(c, larguras[i] - 2 * folga, tamanho, self.medidor, negrito))
                    for i, c in enumerate(celulas)
                )
                * passo
                + 2 * folga
            )

        self.garantir(altura_de(cabecalho, True) + (altura_de(linhas[0], False) if linhas else 0))
        desenhar(cabecalho, True, COR_CABECALHO)
        for n, celulas in enumerate(linhas):
            if self.y + altura_de(celulas, False) > ALTURA - MARGEM - 8:
                self.nova_pagina()
                desenhar(cabecalho, True, COR_CABECALHO)
            desenhar(celulas, False, COR_DESTAQUE if destacar_ultima and n == len(linhas) - 1 else None)
        self.espaco(5)

    def imagem(self, caminho: Path, legenda: str, altura_maxima: float = 300.0) -> None:
        """Figura na largura do texto, com a proporção preservada e a legenda abaixo."""
        pixels = np.round(imread(caminho)[..., :3] * 255).astype(np.uint8)
        largura = UTIL
        altura = largura * pixels.shape[0] / pixels.shape[1]
        if altura > altura_maxima:
            altura = altura_maxima
            largura = altura * pixels.shape[1] / pixels.shape[0]
        linhas = _quebrar(legenda, UTIL, 8.5, self.medidor)
        self.garantir(altura + len(linhas) * 8.5 * self.ENTRELINHA + 14)
        x = MARGEM + (UTIL - largura) / 2
        eixos = self.fig.add_axes([x / LARGURA, 1 - (self.y + altura) / ALTURA, largura / LARGURA, altura / ALTURA])
        eixos.imshow(pixels, interpolation="hanning", aspect="auto")
        eixos.set_axis_off()
        self.y += altura + 4
        for linha in linhas:
            self._texto(MARGEM, self.y + 8.5, linha, 8.5, cor=COR_FRACA)
            self.y += 8.5 * self.ENTRELINHA
        self.espaco(12)


# ---------------------------------------------------------------------------
# Montagem
# ---------------------------------------------------------------------------
def _texto_do_relatorio(doc: _Documento, texto: str) -> None:
    """Texto de uma seção do relatório técnico: as linhas iniciadas por `- ` viram itens de lista."""
    bloco: list[str] = []

    def despejar():
        if bloco:
            doc.paragrafo(" ".join(bloco), tamanho=9.0)
            bloco.clear()

    for linha in texto.splitlines():
        linha = linha.strip()
        if not linha:
            despejar()
        elif linha.startswith("- "):
            despejar()
            doc.lista([linha[2:]])
        else:
            bloco.append(linha)
    despejar()


def _montar(doc: _Documento, d: dict, pasta: Path) -> None:
    paciente, entrada = d.get("paciente") or {}, d.get("entrada") or {}
    doc.paragrafo("Relatório da análise", tamanho=16, negrito=True, depois=2)
    doc.paragrafo(
        f"ela_preditivo {d.get('versao', '')} · gerado em {d.get('gerado_em', '')} · execução {d.get('execucao', '')}",
        tamanho=8.5,
        cor=COR_FRACA,
        depois=8,
    )
    doc.caixa(str(d.get("aviso_legal", "")), COR_AVISO)

    doc.titulo("Dados considerados na análise")
    pares = [("Registro", paciente.get("nome") or "—")]
    if paciente.get("descricao"):
        pares.append(("Descrição", paciente["descricao"]))
    pares += [
        ("Sexo", paciente.get("sexo") or "—"),
        ("Idade atual", paciente.get("idade_atual") or "—"),
        ("Laudo de repetições do C9orf72", paciente.get("laudo_c9orf72") or "—"),
        ("Arquivos analisados", ", ".join(p.get("rotulo", "") for p in d.get("parentes") or []) or "—"),
    ]
    if entrada:
        pares.append(
            ("Simulações", f"{_milhar(entrada.get('n', 0))} (seed {entrada.get('seed')}, motor {entrada.get('motor')})")
        )
    doc.campos([(r, str(v)) for r, v in pares])

    if d.get("linhagens"):
        doc.titulo("Linhagens analisadas")
        doc.paragrafo(
            "τ é a probabilidade de o descendente receber o alelo de risco por aquela linhagem. Com o VCF do próprio "
            "genitor, τ = dosagem/2; reconstruída de avô, avó, tio ou tia, τ = dosagem/4.",
            tamanho=8.5,
            cor=COR_FRACA,
        )
        for l in d["linhagens"]:
            taus = "; ".join(f"{t.get('variante')}: τ = {_num(t.get('tau'), 3)}" for t in l.get("taus") or [])
            doc.campos(
                [(f"Linhagem {l.get('linhagem', '')}", f"{l.get('origem', '')} ({_situacao_da_linhagem(l)})")]
                + ([("", taus)] if taus else [])
            )

    if d.get("avisos"):
        doc.titulo("Observações sobre a entrada")
        doc.lista([str(a) for a in d["avisos"]])

    secoes = _secoes_md(d.get("relatorio_md", ""))
    if not d.get("tem_locus"):
        doc.titulo("Resultado")
        doc.paragrafo(str(d.get("mensagem", "")))
    else:
        c = d.get("combinado") or {}
        doc.titulo("Estimativas combinadas")
        doc.campos(
            [
                (
                    "Risco vitalício de manifestação (qualquer lócus)",
                    f"{_pct(c.get('p_manifesta_qualquer_exato'))}  (IC 95%: {_pct(c.get('p_manifesta_qualquer_q025'))} – "
                    f"{_pct(c.get('p_manifesta_qualquer_q975'))})",
                ),
                ("Probabilidade de herdar ≥ 1 variante de risco", _pct(c.get("p_portador_qualquer_exato"))),
                (
                    "Idade mediana do primeiro início, entre os que manifestam",
                    f"{_num(c.get('idade_mediana_primeiro_inicio'))} anos",
                ),
            ],
            largura_do_rotulo=285.0,
        )
        doc.paragrafo(
            "Combinação dos lóci sob hipótese de independência entre genes. Herdar a variante não é o mesmo que "
            "manifestar a doença: a penetrância é incompleta.",
            tamanho=8.5,
            cor=COR_FRACA,
        )

        doc.titulo("Estimativas por lócus de risco")
        doc.tabela(
            [
                "Lócus",
                "Herança",
                "Dosagem (mãe/pai)",
                "P(herdar)",
                "Penetrância",
                "Risco vitalício (IC 95%)",
                "Idade mediana",
            ],
            _linhas_loci(d),
            (0.24, 0.11, 0.11, 0.12, 0.13, 0.18, 0.11),
            a_direita=(3, 4, 5, 6),
            destacar_ultima=True,
        )
        doc.paragrafo(_notas_loci(d), tamanho=8.0, cor=COR_FRACA)

        if d.get("condicional"):
            doc.titulo("Risco condicionado à idade atual sem sintomas")
            doc.tabela(
                [
                    "Unidade",
                    "P(portador | assintomático)",
                    "Risco em 10 anos",
                    "Risco em 20 anos",
                    "Vitalício residual",
                ],
                _linhas_condicional(d),
                (0.30, 0.19, 0.18, 0.18, 0.15),
                a_direita=(1, 2, 3, 4),
            )
            doc.paragrafo(
                "Para um descendente assintomático na idade informada. Entre parênteses, a banda de 95%.",
                tamanho=8.0,
                cor=COR_FRACA,
            )

    if d.get("qualidade"):
        doc.titulo("Qualidade dos arquivos enviados")
        doc.tabela(
            ["Linhagem", "Registros lidos", "Aprovados no filtro", "Encontrados na base de anotação", "Montagem"],
            _linhas_qualidade(d),
            (0.30, 0.14, 0.18, 0.20, 0.18),
            a_direita=(1, 2, 3),
        )

    figuras = [f.get("nome") for f in d.get("figuras") or [] if f.get("nome") in LEGENDAS_FIGURAS]
    figuras = [nome for nome in figuras if (pasta / "figuras" / nome).is_file()]
    if figuras:
        doc.titulo("Figuras geradas pelo modelo", reserva=320)
        for nome in figuras:
            doc.imagem(pasta / "figuras" / nome, LEGENDAS_FIGURAS[nome])

    if d.get("limitacoes"):
        doc.titulo("O que esta estimativa considera — e o que não considera")
        doc.lista([str(x) for x in d["limitacoes"]])

    trechos = [(t, secoes[t]) for t in SECOES_DO_RELATORIO if secoes.get(t)]
    if trechos:
        doc.titulo("Trechos do relatório técnico da execução")
        doc.paragrafo(
            "Reproduzidos como o artefato os gravou no relatório técnico; nesses trechos os números usam ponto decimal.",
            tamanho=8.5,
            cor=COR_FRACA,
        )
        for titulo, texto in trechos:
            doc.paragrafo(titulo, tamanho=10, negrito=True, depois=2)
            _texto_do_relatorio(doc, texto)


def gerar_pdf(dados: dict, dir_execucao: str | Path, destino: str | Path) -> Path:
    """Grava em `destino` o PDF da análise descrita por `dados` (a resposta de `/api/analisar`), com as figuras de
    `dir_execucao/figuras`. A escrita é feita em arquivo temporário e trocada de uma vez, para que ninguém leia um
    PDF pela metade. Os metadados não levam nome do paciente, nome de arquivo nem caminho da máquina."""
    destino = Path(destino)
    temporario = destino.with_name(f".{destino.name}.{uuid.uuid4().hex}.tmp")
    versao = str(dados.get("versao", "")).strip()
    metadados = {
        "Title": "Relatório da análise — ela_preditivo",
        "Author": f"ela_preditivo {versao}".strip(),
        "Subject": "Probabilidade de transmissão, risco de manifestação e idade de início",
    }
    rodape = f"ela_preditivo {versao} — instrumento experimental de apoio à decisão; não constitui diagnóstico"
    try:
        with PdfPages(temporario, metadata=metadados) as pdf:
            doc = _Documento(pdf, rodape)
            _montar(doc, dados, Path(dir_execucao))
            doc.fechar()
        os.replace(temporario, destino)
    finally:
        temporario.unlink(missing_ok=True)
    return destino
