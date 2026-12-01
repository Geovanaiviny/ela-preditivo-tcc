/* Interação da tela única: anexar os três arquivos, validar, chamar /api/analisar e desenhar o resultado.
   Nenhum cálculo é feito aqui: todos os números vêm do pipeline em Python. O gráfico apenas desenha as séries
   F(t), F_q025 e F_q975 que o servidor devolveu. Sem dependências externas e sem etapa de build. */

(function () {
  "use strict";

  var CAMPOS = ["csv_paciente"];
  var ROTULOS = { csv_paciente: "CSV com os dados do paciente" };
  var EXTENSOES = { csv_paciente: ".csv" };
  var CORES = ["#1890ff", "#722ed1", "#13c2c2", "#fa8c16", "#eb2f96"];

  // Parentescos aceitos. O rótulo é o que aparece no seletor; `pistas` são pedaços de nome de arquivo que
  // servem de palpite inicial — o usuário sempre confirma, porque o parentesco muda o cálculo.
  var PARENTESCOS = [
    { valor: "mae", rotulo: "Mãe", linhagem: "materna", pistas: ["mae", "mãe", "mother"] },
    { valor: "avo_materna", rotulo: "Avó materna", linhagem: "materna", pistas: ["avo_materna", "avomaterna"] },
    { valor: "avo_materno", rotulo: "Avô materno", linhagem: "materna", pistas: ["avo_materno", "avomaterno"] },
    { valor: "tio_materno", rotulo: "Tio ou tia materno(a)", linhagem: "materna", pistas: ["tio_materno", "tia_materna"] },
    { valor: "pai", rotulo: "Pai", linhagem: "paterna", pistas: ["pai", "father"] },
    { valor: "avo_paterna", rotulo: "Avó paterna", linhagem: "paterna", pistas: ["avo_paterna", "avopaterna"] },
    { valor: "avo_paterno", rotulo: "Avô paterno", linhagem: "paterna", pistas: ["avo_paterno", "avopaterno"] },
    { valor: "tio_paterno", rotulo: "Tio ou tia paterno(a)", linhagem: "paterna", pistas: ["tio_paterno", "tia_paterna"] }
  ];

  function rotuloParentesco(valor) {
    for (var i = 0; i < PARENTESCOS.length; i++) if (PARENTESCOS[i].valor === valor) return PARENTESCOS[i].rotulo;
    return valor || "não informado";
  }

  function palpiteParentesco(nomeArquivo) {
    var n = nomeArquivo.toLowerCase();
    var melhor = null, tamanho = 0;
    PARENTESCOS.forEach(function (p) {
      p.pistas.forEach(function (pista) {
        if (n.indexOf(pista) !== -1 && pista.length > tamanho) { melhor = p.valor; tamanho = pista.length; }
      });
    });
    return melhor;
  }

  var $ = function (s, raiz) { return (raiz || document).querySelector(s); };
  var $$ = function (s, raiz) { return Array.prototype.slice.call((raiz || document).querySelectorAll(s)); };

  function el(tag, attrs, filhos) {
    var n = document.createElement(tag);
    Object.keys(attrs || {}).forEach(function (k) {
      if (k === "class") n.className = attrs[k];
      else if (k === "html") n.innerHTML = attrs[k];
      else if (k === "text") n.textContent = attrs[k];
      else n.setAttribute(k, attrs[k]);
    });
    (filhos || []).forEach(function (f) { if (f) n.appendChild(f); });
    return n;
  }

  function svgEl(tag, attrs) {
    var n = document.createElementNS("http://www.w3.org/2000/svg", tag);
    Object.keys(attrs || {}).forEach(function (k) { n.setAttribute(k, attrs[k]); });
    return n;
  }

  function pct(x, casas) {
    if (x === null || x === undefined || isNaN(x)) return "—";
    return (100 * x).toFixed(casas === undefined ? 1 : casas).replace(".", ",") + "%";
  }
  function num(x, casas) {
    if (x === null || x === undefined || isNaN(x)) return "—";
    return Number(x).toFixed(casas === undefined ? 1 : casas).replace(".", ",");
  }
  function tamanho(bytes) {
    if (bytes < 1024) return bytes + " B";
    if (bytes < 1024 * 1024) return (bytes / 1024).toFixed(1).replace(".", ",") + " kB";
    return (bytes / 1048576).toFixed(1).replace(".", ",") + " MB";
  }

  // ── Anexos ────────────────────────────────────────────────────────────────
  var anexados = {};   // CSV do paciente
  var vcfs = [];       // [{arquivo, parentesco}] — um por VCF enviado
  var proximoId = 0;

  function desenharListaVcfs() {
    var lista = $("#lista-vcfs");
    var area = $('[data-campo="vcfs"]');
    lista.innerHTML = "";
    if (!vcfs.length) {
      lista.hidden = true;
      area.classList.remove("preenchida", "invalida");
      $(".area-texto", area).textContent = "Clique ou arraste os arquivos até a área de envio";
      return;
    }
    var usados = {};
    vcfs.forEach(function (v) { if (v.parentesco) usados[v.parentesco] = (usados[v.parentesco] || 0) + 1; });

    vcfs.forEach(function (v) {
      var li = el("li", { class: v.parentesco ? "" : "sem-parentesco" });
      var clipe = svgEl("svg", { class: "clipe", viewBox: "0 0 24 24", "aria-hidden": "true" });
      clipe.appendChild(svgEl("path", {
        d: "M16.5 6v11.5a4 4 0 0 1-8 0V5a2.5 2.5 0 0 1 5 0v10.5a1 1 0 0 1-2 0V6H10v9.5a2.5 2.5 0 0 0 5 0V5a4 4 0 0 0-8 0v12.5a5.5 5.5 0 0 0 11 0V6h-1.5z"
      }));
      li.appendChild(clipe);
      li.appendChild(el("span", { class: "nome", text: v.arquivo.name }));
      li.appendChild(el("span", { class: "tamanho", text: tamanho(v.arquivo.size) }));

      var sel = el("select", { "aria-label": "Parentesco de " + v.arquivo.name });
      sel.appendChild(el("option", { value: "", text: "— de quem é este arquivo? —" }));
      PARENTESCOS.forEach(function (p) {
        var o = el("option", { value: p.valor, text: p.rotulo });
        if (p.valor === v.parentesco) o.selected = true;
        if (usados[p.valor] && p.valor !== v.parentesco) { o.disabled = true; o.text = p.rotulo + " (já usado)"; }
        sel.appendChild(o);
      });
      if (!v.parentesco) sel.classList.add("vazio");
      sel.addEventListener("change", function () { v.parentesco = sel.value; desenharListaVcfs(); atualizarBotao(); });
      li.appendChild(sel);

      // Laudo de repetições do C9orf72: a expansão GGGGCC não é lida de VCF de variantes curtas (TCC 4.2.1),
      // então entra aqui, por parente, ou pela coluna c9orf72_<parentesco> do CSV.
      var rep = el("input", {
        type: "text", class: "repeticoes", inputmode: "numeric", placeholder: "C9orf72: repetições",
        title: "Opcional. Número de repetições GGGGCC do laudo laboratorial deste parente (um valor para o maior "
             + "alelo, ou dois separados por espaço). A expansão do C9orf72 não é detectada pelo VCF.",
        "aria-label": "Repetições GGGGCC do C9orf72 de " + v.arquivo.name + " (opcional)"
      });
      rep.value = v.repeticoes || "";
      rep.addEventListener("input", function () { v.repeticoes = rep.value; });
      li.appendChild(rep);

      var remover = el("button", { type: "button", class: "remover", text: "Remover",
                                   "aria-label": "Remover " + v.arquivo.name });
      remover.addEventListener("click", function () {
        vcfs = vcfs.filter(function (x) { return x.id !== v.id; });
        desenharListaVcfs(); atualizarBotao();
      });
      li.appendChild(remover);
      lista.appendChild(li);
    });
    lista.hidden = false;
    area.classList.add("preenchida");
    area.classList.remove("invalida");
    $(".area-texto", area).textContent = "Clique ou arraste para adicionar mais arquivos";
  }

  function adicionarVcfs(arquivos) {
    Array.prototype.forEach.call(arquivos, function (a) {
      if (!a || a.name.toLowerCase().slice(-4) !== ".vcf") return;
      var jaTem = vcfs.some(function (v) { return v.arquivo.name === a.name && v.arquivo.size === a.size; });
      if (jaTem) return;
      var palpite = palpiteParentesco(a.name);
      if (palpite && vcfs.some(function (v) { return v.parentesco === palpite; })) palpite = null;
      vcfs.push({ id: proximoId++, arquivo: a, parentesco: palpite, repeticoes: "" });
    });
    desenharListaVcfs();
    atualizarBotao();
  }

  function desenharAnexo(campo) {
    var caixa = $('[data-anexo="' + campo + '"]');
    var area = $('[data-campo="' + campo + '"]');
    var arquivo = anexados[campo];
    caixa.innerHTML = "";
    if (!arquivo) {
      caixa.hidden = true;
      area.classList.remove("preenchida", "invalida");
      $(".area-texto", area).textContent = "Clique ou arraste o arquivo até a área de envio";
      return;
    }
    var clipe = svgEl("svg", { class: "clipe", viewBox: "0 0 24 24", "aria-hidden": "true" });
    clipe.appendChild(svgEl("path", {
      d: "M16.5 6v11.5a4 4 0 0 1-8 0V5a2.5 2.5 0 0 1 5 0v10.5a1 1 0 0 1-2 0V6H10v9.5a2.5 2.5 0 0 0 5 0V5a4 4 0 0 0-8 0v12.5a5.5 5.5 0 0 0 11 0V6h-1.5z"
    }));
    var remover = el("button", { type: "button", class: "remover", "aria-label": "Remover " + ROTULOS[campo], text: "Remover" });
    remover.addEventListener("click", function () { definirArquivo(campo, null); });
    caixa.appendChild(clipe);
    caixa.appendChild(el("span", { text: arquivo.name }));
    caixa.appendChild(el("span", { class: "tamanho", text: tamanho(arquivo.size) }));
    caixa.appendChild(remover);
    caixa.hidden = false;
    area.classList.add("preenchida");
    area.classList.remove("invalida");
    $(".area-texto", area).textContent = "Arquivo anexado — clique para trocar";
  }

  function definirArquivo(campo, arquivo) {
    anexados[campo] = arquivo || null;
    if (!arquivo) $("#" + campo).value = "";
    desenharAnexo(campo);
    atualizarBotao();
  }

  function atualizarBotao() {
    var temCsv = !!anexados.csv_paciente;
    var temVcf = vcfs.length > 0;
    var todosComParentesco = vcfs.every(function (v) { return !!v.parentesco; });
    var completo = temCsv && temVcf && todosComParentesco;
    $("#executar").disabled = !completo;
    $("#executar").title = completo
      ? ""
      : !temCsv ? "Envie o CSV com os dados do paciente"
      : !temVcf ? "Envie pelo menos um arquivo VCF"
      : "Informe o parentesco de cada arquivo enviado";
  }

  (function () {
    var area = $('[data-campo="vcfs"]');
    var input = $("#vcfs");
    area.addEventListener("click", function () { input.click(); });
    area.addEventListener("keydown", function (e) {
      if (e.key === "Enter" || e.key === " ") { e.preventDefault(); input.click(); }
    });
    input.addEventListener("change", function () { adicionarVcfs(input.files); input.value = ""; });
    ["dragenter", "dragover"].forEach(function (ev) {
      area.addEventListener(ev, function (e) { e.preventDefault(); area.classList.add("arrastando"); });
    });
    ["dragleave", "drop"].forEach(function (ev) {
      area.addEventListener(ev, function (e) { e.preventDefault(); area.classList.remove("arrastando"); });
    });
    area.addEventListener("drop", function (e) {
      if (e.dataTransfer && e.dataTransfer.files) adicionarVcfs(e.dataTransfer.files);
    });
  })();

  CAMPOS.forEach(function (campo) {
    var area = $('[data-campo="' + campo + '"]');
    var input = $("#" + campo);
    area.addEventListener("click", function () { input.click(); });
    area.addEventListener("keydown", function (e) {
      if (e.key === "Enter" || e.key === " ") { e.preventDefault(); input.click(); }
    });
    input.addEventListener("change", function () { definirArquivo(campo, input.files[0] || null); });
    ["dragenter", "dragover"].forEach(function (ev) {
      area.addEventListener(ev, function (e) { e.preventDefault(); area.classList.add("arrastando"); });
    });
    ["dragleave", "drop"].forEach(function (ev) {
      area.addEventListener(ev, function (e) { e.preventDefault(); area.classList.remove("arrastando"); });
    });
    area.addEventListener("drop", function (e) {
      var f = e.dataTransfer && e.dataTransfer.files && e.dataTransfer.files[0];
      if (f) definirArquivo(campo, f);
    });
  });

  // ── Mensagens ─────────────────────────────────────────────────────────────
  function mensagem(titulo, itens, tipo) {
    var caixa = $("#mensagens");
    caixa.className = "mensagens" + (tipo ? " " + tipo : "");
    caixa.innerHTML = "";
    caixa.appendChild(el("strong", { text: titulo }));
    if (itens && itens.length) {
      var ul = el("ul", {});
      itens.forEach(function (t) { ul.appendChild(el("li", { text: t })); });
      caixa.appendChild(ul);
    }
    caixa.hidden = false;
    caixa.scrollIntoView({ block: "nearest", behavior: "smooth" });
  }
  function limparMensagem() { $("#mensagens").hidden = true; }

  // ── Abas ──────────────────────────────────────────────────────────────────
  function mostrarAba(qual) {
    var envio = qual === "envio";
    $("#aba-envio").classList.toggle("ativa", envio);
    $("#aba-resultado").classList.toggle("ativa", !envio);
    $("#aba-envio").setAttribute("aria-selected", String(envio));
    $("#aba-resultado").setAttribute("aria-selected", String(!envio));
    $("#painel-envio").hidden = !envio;
    $("#painel-resultado").hidden = envio;
  }
  $("#aba-envio").addEventListener("click", function () { mostrarAba("envio"); });
  $("#aba-resultado").addEventListener("click", function () {
    if (!$("#aba-resultado").disabled) mostrarAba("resultado");
  });

  // ── Gráfico F(t) ──────────────────────────────────────────────────────────
  function grafico(series) {
    var L = 58, R = 18, T = 16, B = 44, W = 820, H = 380;
    var ix = W - L - R, iy = H - T - B;
    var tMax = 0, fMax = 0;
    series.forEach(function (s) {
      tMax = Math.max(tMax, s.t[s.t.length - 1]);
      s.F_q975.concat(s.F).forEach(function (v) { if (v !== null && v > fMax) fMax = v; });
    });
    var yMax = Math.min(1, Math.max(0.05, Math.ceil(fMax * 110) / 100));
    var X = function (t) { return L + (t / tMax) * ix; };
    var Y = function (f) { return T + iy - (f / yMax) * iy; };

    var svg = svgEl("svg", {
      class: "grafico", viewBox: "0 0 " + W + " " + H, role: "img", preserveAspectRatio: "xMidYMid meet",
      "aria-label": "Curvas de risco acumulado F(t) por idade, com banda de credibilidade de 95 por cento"
    });

    // grade e eixo Y
    var passos = 5;
    for (var i = 0; i <= passos; i++) {
      var v = (yMax * i) / passos, y = Y(v);
      svg.appendChild(svgEl("line", { x1: L, y1: y, x2: W - R, y2: y, stroke: "#f0f0f0", "stroke-width": 1 }));
      var rot = svgEl("text", { x: L - 10, y: y + 4, "text-anchor": "end", "font-size": 11, fill: "#8c8c8c" });
      rot.textContent = (100 * v).toFixed(0) + "%";
      svg.appendChild(rot);
    }
    // eixo X
    var passoT = tMax > 80 ? 10 : 5;
    for (var t = 0; t <= tMax; t += passoT) {
      var x = X(t);
      svg.appendChild(svgEl("line", { x1: x, y1: T, x2: x, y2: T + iy, stroke: "#fafafa", "stroke-width": 1 }));
      var rt = svgEl("text", { x: x, y: T + iy + 18, "text-anchor": "middle", "font-size": 11, fill: "#8c8c8c" });
      rt.textContent = String(t);
      svg.appendChild(rt);
    }
    svg.appendChild(svgEl("line", { x1: L, y1: T + iy, x2: W - R, y2: T + iy, stroke: "#d9d9d9", "stroke-width": 1 }));
    svg.appendChild(svgEl("line", { x1: L, y1: T, x2: L, y2: T + iy, stroke: "#d9d9d9", "stroke-width": 1 }));

    var tx = svgEl("text", { x: L + ix / 2, y: H - 8, "text-anchor": "middle", "font-size": 12, fill: "#595959" });
    tx.textContent = "Idade do descendente (anos)";
    svg.appendChild(tx);
    var ty = svgEl("text", { x: 14, y: T + iy / 2, "text-anchor": "middle", "font-size": 12, fill: "#595959",
                             transform: "rotate(-90 14 " + (T + iy / 2) + ")" });
    ty.textContent = "Risco acumulado F(t)";
    svg.appendChild(ty);

    // banda de 95 % — desenhada para a unidade combinada; se só houver um lócus, para ele
    var comBanda = series.filter(function (s) { return s.combinado; });
    if (!comBanda.length && series.length === 1) comBanda = series;
    comBanda.forEach(function (s) {
      var d = "";
      s.t.forEach(function (t, i) { d += (i ? "L" : "M") + X(t) + "," + Y(s.F_q975[i]); });
      for (var i = s.t.length - 1; i >= 0; i--) d += "L" + X(s.t[i]) + "," + Y(s.F_q025[i]);
      svg.appendChild(svgEl("path", { d: d + "Z", fill: "#1890ff", "fill-opacity": 0.15, stroke: "none" }));
    });

    // linhas F(t)
    series.forEach(function (s, k) {
      var cor = s.combinado ? "#1890ff" : CORES[(k + 1) % CORES.length];
      var d = "";
      s.t.forEach(function (t, i) { d += (i ? "L" : "M") + X(t) + "," + Y(s.F[i]); });
      svg.appendChild(svgEl("path", {
        d: d, fill: "none", stroke: cor, "stroke-width": s.combinado ? 2.5 : 1.8,
        "stroke-dasharray": s.combinado ? "" : "6 3", "stroke-linejoin": "round"
      }));
      s.cor = cor;
    });

    var legenda = el("div", { class: "legenda-grafico" });
    series.forEach(function (s) {
      var amostra = el("span", { class: "amostra linha" });
      amostra.style.background = s.cor;
      legenda.appendChild(el("span", {}, [amostra, el("span", { text: s.unidade })]));
    });
    var banda = el("span", { class: "amostra" });
    banda.style.background = "rgba(24,144,255,.15)";
    banda.style.border = "1px solid rgba(24,144,255,.4)";
    legenda.appendChild(el("span", {}, [banda, el("span", { text: "banda de credibilidade de 95%" })]));

    return el("div", {}, [svg, legenda]);
  }

  // ── Tabelas ───────────────────────────────────────────────────────────────
  function tabela(colunas, linhas, legenda) {
    var t = el("table", { class: "dados" });
    if (legenda) t.appendChild(el("caption", { text: legenda }));
    var thead = el("thead", {});
    var tr = el("tr", {});
    colunas.forEach(function (c) { tr.appendChild(el("th", { class: c.num ? "num" : "", scope: "col", text: c.titulo })); });
    thead.appendChild(tr);
    t.appendChild(thead);
    var tbody = el("tbody", {});
    linhas.forEach(function (linha) {
      var ltr = el("tr", { class: linha.__classe || "" });
      colunas.forEach(function (c) {
        var v = c.valor(linha);
        var td = el("td", { class: c.num ? "num" : "" });
        if (v instanceof Node) td.appendChild(v); else td.textContent = v;
        ltr.appendChild(td);
      });
      tbody.appendChild(ltr);
    });
    t.appendChild(tbody);
    return el("div", { class: "rolagem" }, [t]);
  }

  function secao(titulo, nota, conteudo) {
    return el("section", { class: "secao" }, [
      el("h2", { text: titulo }),
      nota ? el("p", { class: "nota", text: nota }) : null,
      conteudo
    ]);
  }

  function tag(texto, tipo) { return el("span", { class: "tag " + tipo, text: texto }); }

  // ── Render do resultado ───────────────────────────────────────────────────
  // Download do resultado: o PDF existe sempre; o CSV das estimativas, só quando há lócus de risco
  function barraDownloads(d) {
    var links = d.downloads || {};
    if (!links.pdf && !links.csv) return null;
    return el("div", { class: "acoes downloads" }, [
      links.pdf ? el("a", { class: "botao primario", href: links.pdf, download: "", text: "Baixar relatório (PDF)" }) : null,
      links.csv ? el("a", { class: "botao", href: links.csv, download: "", text: "Baixar estimativas (CSV)" }) : null,
      el("span", { class: "nota", text: "O PDF leva alguns segundos na primeira vez." })
    ]);
  }

  function desenharResultado(d) {
    var alvo = $("#resultado");
    alvo.innerHTML = "";
    var barra = barraDownloads(d);
    if (barra) alvo.appendChild(barra);

    // ficha do paciente
    var ficha = el("dl", { class: "ficha" });
    [["Registro", d.paciente.nome], ["Sexo", d.paciente.sexo], ["Idade atual", d.paciente.idade_atual],
     ["Laudo de repetições do C9orf72", d.paciente.laudo_c9orf72],
     ["Arquivos analisados", (d.parentes || []).map(function (p) { return p.rotulo; }).join(", ") || "—"],
     ["Simulações", d.entrada.n.toLocaleString("pt-BR") + " (seed " + d.entrada.seed + ", motor " + d.entrada.motor + ")"]
    ].forEach(function (par) {
      ficha.appendChild(el("dt", { text: par[0] }));
      ficha.appendChild(el("dd", { text: String(par[1]) }));
    });
    alvo.appendChild(secao("Dados considerados na análise",
      "Lidos do CSV enviado. Análise gerada em " + d.gerado_em + ".", el("div", { class: "cartao" }, [ficha])));

    // linhagens: de onde veio a informação de cada lado
    if (d.linhagens && d.linhagens.length) {
      var grade = el("div", { class: "resumo-linhagens" });
      d.linhagens.forEach(function (l) {
        var taus = (l.taus || []).map(function (t) {
          return el("div", { class: "sub", text: t.variante + ": τ = " + num(t.tau, 3) });
        });
        grade.appendChild(el("div", { class: "bloco" }, [
          el("div", { class: "titulo", text: "Linhagem " + l.linhagem }),
          el("div", { class: "origem", text: l.origem }),
          l.reconstruida
            ? tag("reconstruída a partir de parente", "atencao")
            : (l.origem === "sem informação" ? tag("sem dados", "atencao") : tag("genitor com VCF", "ok"))
        ].concat(taus)));
      });
      alvo.appendChild(secao("Linhagens analisadas",
        "τ é a probabilidade de o descendente receber o alelo de risco por aquela linhagem. Com o VCF do próprio " +
        "genitor, τ = dosagem/2; reconstruída de avô, avó, tio ou tia, τ = dosagem/4 — metade da informação, " +
        "porque o genótipo do genitor não foi observado e entra marginalizado.",
        grade));
    }

    if (d.avisos && d.avisos.length) {
      var ul = el("ul", { class: "lista-limites" });
      d.avisos.forEach(function (a) { ul.appendChild(el("li", { text: a })); });
      alvo.appendChild(el("div", { class: "mensagens atencao" }, [el("strong", { text: "Observações sobre a entrada" }), ul]));
    }

    if (!d.tem_locus) {
      alvo.appendChild(secao("Resultado", null, el("div", { class: "cartao" }, [el("p", { text: d.mensagem })])));
      alvo.appendChild(relatorioBruto(d));
      return;
    }

    // destaques
    var c = d.combinado;
    var destaques = el("div", { class: "destaques" }, [
      el("div", { class: "destaque" }, [
        el("div", { class: "valor", text: pct(c.p_manifesta_qualquer_exato) }),
        el("div", { class: "legenda", text: "risco vitalício de manifestação (qualquer lócus)" }),
        el("div", { class: "faixa-ic", text: "IC 95%: " + pct(c.p_manifesta_qualquer_q025) + " – " + pct(c.p_manifesta_qualquer_q975) })
      ]),
      el("div", { class: "destaque" }, [
        el("div", { class: "valor", text: pct(c.p_portador_qualquer_exato) }),
        el("div", { class: "legenda", text: "probabilidade de herdar ≥ 1 variante de risco" })
      ]),
      el("div", { class: "destaque" }, [
        el("div", { class: "valor", text: num(c.idade_mediana_primeiro_inicio) + " anos" }),
        el("div", { class: "legenda", text: "idade mediana do primeiro início, entre os que manifestam" })
      ])
    ]);
    alvo.appendChild(secao("Estimativas combinadas",
      "Combinação dos lóci sob hipótese de independência entre genes. Herdar a variante não é o mesmo que manifestar a doença: a penetrância é incompleta.",
      el("div", { class: "cartao" }, [destaques])));

    // curvas
    alvo.appendChild(secao("Curva de risco acumulado F(t) com banda de 95%",
      "F(t) = P(portador) × penetrância × G(t), calculada pelo modelo. A banda propaga a incerteza publicada da penetrância (prior Beta).",
      grafico(d.curvas)));

    // tabela por lócus
    var linhas = d.loci.map(function (l) { return l; });
    linhas.push({
      variante: "Qualquer lócus (combinado)", heranca: "independência",
      dosagem_mae: "", dosagem_pai: "",
      p_portador_exato: c.p_portador_qualquer_exato,
      penetrancia_media: null,
      p_manifesta_exato: c.p_manifesta_qualquer_exato,
      p_manifesta_q025: c.p_manifesta_qualquer_q025, p_manifesta_q975: c.p_manifesta_qualquer_q975,
      idade_mediana_exata: null, idade_mediana_mc: c.idade_mediana_primeiro_inicio,
      __classe: "combinado"
    });
    alvo.appendChild(secao("Estimativas por lócus de risco", null, tabela([
      { titulo: "Lócus", valor: function (l) { return l.variante; } },
      { titulo: "Herança", valor: function (l) {
          return l.heranca === "independência" ? tag("combinado", "neutra")
               : tag(l.heranca, l.heranca === "recessiva" ? "neutra" : "atencao"); } },
      { titulo: "Dosagem (mãe/pai)", valor: function (l) {
          return l.dosagem_mae === "" ? "—" : l.dosagem_mae + " / " + l.dosagem_pai; } },
      { titulo: "P(herdar)", num: true, valor: function (l) { return pct(l.p_portador_exato); } },
      { titulo: "Penetrância", num: true, valor: function (l) { return pct(l.penetrancia_media); } },
      { titulo: "Risco vitalício (IC 95%)", num: true, valor: function (l) {
          return el("div", {}, [
            el("div", { text: pct(l.p_manifesta_exato) }),
            el("div", { class: "sub", text: pct(l.p_manifesta_q025) + "–" + pct(l.p_manifesta_q975) })
          ]); } },
      { titulo: "Idade mediana", num: true, valor: function (l) {
          var v = l.idade_mediana_exata !== null && l.idade_mediana_exata !== undefined
                ? l.idade_mediana_exata : l.idade_mediana_mc;
          return num(v); } }
    ], linhas, "Tabela — probabilidade de transmissão, penetrância e risco vitalício por lócus, com intervalo de credibilidade de 95%. Idade mediana de início em anos, entre os que manifestam.")));

    // risco condicional
    if (d.condicional && d.condicional.length) {
      alvo.appendChild(secao("Risco condicionado à idade atual sem sintomas",
        "Para um descendente assintomático na idade informada no CSV.", tabela([
          { titulo: "Unidade", valor: function (l) { return l.unidade; } },
          { titulo: "P(portador | assintomático)", num: true, valor: function (l) { return pct(l.p_portador_condicional); } },
          { titulo: "Risco em 10 anos", num: true, valor: function (l) {
              return pct(l.risco_10_anos) + " (" + pct(l.risco_10_anos_q025) + "–" + pct(l.risco_10_anos_q975) + ")"; } },
          { titulo: "Risco em 20 anos", num: true, valor: function (l) {
              return pct(l.risco_20_anos) + " (" + pct(l.risco_20_anos_q025) + "–" + pct(l.risco_20_anos_q975) + ")"; } },
          { titulo: "Vitalício residual", num: true, valor: function (l) { return pct(l.risco_vitalicio); } }
        ], d.condicional, "Tabela — risco condicional com banda de 95%.")));
    }

    // qualidade dos dados
    var origemPorLado = {};
    (d.linhagens || []).forEach(function (l) {
      origemPorLado[l.linhagem === "materna" ? "mae" : "pai"] = l.origem;
    });
    var qlinhas = Object.keys(d.qualidade).map(function (lado) {
      var q = d.qualidade[lado];
      var linha = lado === "mae" ? "materna" : "paterna";
      q.__lado = origemPorLado[lado] ? linha + " (" + origemPorLado[lado] + ")" : linha;
      return q;
    });
    alvo.appendChild(secao("Qualidade dos arquivos enviados", null, tabela([
      { titulo: "Linhagem", valor: function (q) { return q.__lado; } },
      { titulo: "Registros lidos", num: true, valor: function (q) { return String(q.registros); } },
      { titulo: "Aprovados no filtro", num: true, valor: function (q) {
          return q.aprovados + " (" + pct(q.taxa_aprovacao, 0) + ")"; } },
      { titulo: "Encontrados na base de anotação", num: true, valor: function (q) { return String(q.anotadas); } },
      { titulo: "Montagem", valor: function (q) {
          return tag(q.montagem, q.montagem_coerente ? "ok" : "atencao"); } }
    ], qlinhas)));

    // figuras do pipeline
    if (d.figuras && d.figuras.length) {
      var nomes = {
        "figura_04_risco_temporal.png": "Figura 4 — F(t) e S(t) com banda de credibilidade e Kaplan-Meier sobreposto",
        "figura_08_hazard.png": "Figura 8 — função de risco instantâneo h(t)",
        "figura_05_idade_inicio.png": "Figura 5 — distribuição simulada da idade de início",
        "figura_01_dag.png": "Figura 1 — Rede Bayesiana (DAG) do modelo"
      };
      // uma figura por linha, na largura do painel; o clique abre o PNG em tamanho real em outra aba
      var grade = el("div", { class: "figuras" });
      d.figuras.forEach(function (f) {
        grade.appendChild(el("figure", {}, [
          el("a", { href: f.url, target: "_blank", rel: "noopener", title: "Abrir a figura em tamanho real" }, [
            el("img", { src: f.url, alt: nomes[f.nome] || f.nome })
          ]),
          el("figcaption", { text: nomes[f.nome] || f.nome })
        ]));
      });
      alvo.appendChild(secao("Figuras geradas pelo modelo",
        "Geradas para esta análise pelo mesmo pipeline que produz os resultados do TCC. Clique na figura para abrir em tamanho real.",
        grade));
    }

    // limitações
    var ul2 = el("ul", { class: "lista-limites" });
    d.limitacoes.forEach(function (t) { ul2.appendChild(el("li", { text: t })); });
    alvo.appendChild(secao("O que esta estimativa considera — e o que não considera", null,
      el("div", { class: "cartao" }, [ul2])));

    alvo.appendChild(relatorioBruto(d));
  }

  function relatorioBruto(d) {
    var det = el("details", { class: "relatorio" });
    det.appendChild(el("summary", { text: "Relatório técnico completo desta execução (Markdown)" }));
    det.appendChild(el("pre", { text: d.relatorio_md || "" }));
    return secao("Relatório", null, det);
  }

  // ── Envio ─────────────────────────────────────────────────────────────────
  $("#limpar").addEventListener("click", function () {
    CAMPOS.forEach(function (c) { definirArquivo(c, null); });
    vcfs = [];
    desenharListaVcfs();
    limparMensagem();
    $("#resultado").innerHTML = "";
    $("#aba-resultado").disabled = true;
    mostrarAba("envio");
  });

  $("#formulario").addEventListener("submit", function (e) {
    e.preventDefault();
    limparMensagem();

    var problemas = [];
    CAMPOS.forEach(function (campo) {
      var a = anexados[campo];
      var area = $('[data-campo="' + campo + '"]');
      if (!a) {
        problemas.push(ROTULOS[campo] + ": arquivo obrigatório não enviado");
        area.classList.add("invalida");
      } else if (a.name.toLowerCase().slice(-EXTENSOES[campo].length) !== EXTENSOES[campo]) {
        problemas.push(ROTULOS[campo] + ": “" + a.name + "” não tem a extensão esperada (" + EXTENSOES[campo] + ")");
        area.classList.add("invalida");
      }
    });
    var areaVcf = $('[data-campo="vcfs"]');
    if (!vcfs.length) {
      problemas.push("Envie pelo menos um arquivo VCF");
      areaVcf.classList.add("invalida");
    }
    vcfs.forEach(function (v) {
      if (!v.parentesco) problemas.push("“" + v.arquivo.name + "”: informe de quem é o arquivo");
    });
    var porParentesco = {};
    vcfs.forEach(function (v) {
      if (v.parentesco) porParentesco[v.parentesco] = (porParentesco[v.parentesco] || 0) + 1;
    });
    Object.keys(porParentesco).forEach(function (k) {
      if (porParentesco[k] > 1) problemas.push(rotuloParentesco(k) + ": mais de um arquivo com o mesmo parentesco");
    });
    if (problemas.length) {
      mensagem("Não foi possível iniciar a análise:", problemas);
      return;
    }

    var linhagensPresentes = {};
    vcfs.forEach(function (v) {
      PARENTESCOS.forEach(function (p) { if (p.valor === v.parentesco) linhagensPresentes[p.linhagem] = true; });
    });
    var faltando = ["materna", "paterna"].filter(function (l) { return !linhagensPresentes[l]; });

    var dados = new FormData();
    CAMPOS.forEach(function (c) { dados.append(c, anexados[c]); });
    vcfs.forEach(function (v, i) {
      dados.append("vcf_" + i, v.arquivo);
      dados.append("parentesco_" + i, v.parentesco);
      if ((v.repeticoes || "").trim()) dados.append("c9orf72_" + i, v.repeticoes.trim());
    });

    $("#executar").disabled = true;
    $("#limpar").disabled = true;
    $("#progresso").hidden = false;
    $("#progresso-texto").textContent = "Validando os arquivos e executando o modelo…";

    fetch("/api/analisar", { method: "POST", body: dados })
      .then(function (r) { return r.json().then(function (j) { return { ok: r.ok, corpo: j }; }); })
      .then(function (resposta) {
        if (!resposta.ok || !resposta.corpo.ok) {
          var titulos = {
            arquivos: "Arquivos obrigatórios ausentes ou inválidos:",
            csv: "O CSV do paciente foi recusado:",
            vcf: "Um dos arquivos VCF foi recusado:",
            execucao: "A análise falhou:"
          };
          mensagem(titulos[resposta.corpo.etapa] || "A análise falhou:", resposta.corpo.problemas || []);
          return;
        }
        mensagem(
          "Arquivos aceitos e análise concluída.",
          faltando.map(function (l) {
            return "Nenhum arquivo da linhagem " + l + ": a transmissão por essa via foi tratada como ausente, " +
                   "e o risco pode estar subestimado se houver variante de risco desse lado.";
          }),
          faltando.length ? "atencao" : "ok"
        );
        desenharResultado(resposta.corpo);
        $("#aba-resultado").disabled = false;
        mostrarAba("resultado");
        window.scrollTo({ top: 0, behavior: "smooth" });
      })
      .catch(function (erro) {
        mensagem("Não foi possível falar com o servidor:", [String(erro)]);
      })
      .finally(function () {
        $("#executar").disabled = false;
        $("#limpar").disabled = false;
        $("#progresso").hidden = true;
        atualizarBotao();
      });
  });

  CAMPOS.forEach(desenharAnexo);
  atualizarBotao();
})();
