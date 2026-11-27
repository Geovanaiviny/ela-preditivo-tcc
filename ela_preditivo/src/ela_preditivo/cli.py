"""Interface de linha de comando: ela-preditivo {gerar-cenarios | executar | avaliar | tudo}."""

from __future__ import annotations

import argparse
import os
import sys

os.environ.setdefault("PYTENSOR_FLAGS", "cxx=")

from . import AVISO_LEGAL, __version__  # noqa: E402


def _inteiro_positivo(valor: str) -> int:
    n = int(valor)
    if n < 1:
        raise argparse.ArgumentTypeError(f"precisa ser um inteiro a partir de 1 (recebido: {valor})")
    return n


def _idade(valor: str) -> float:
    idade = float(valor)
    if not idade >= 0:
        raise argparse.ArgumentTypeError(f"a idade não pode ser negativa (recebido: {valor})")
    return idade


def construir_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(
        prog="ela-preditivo",
        description="Protótipo de apoio ao aconselhamento genético preditivo da ELA (TCC). " + AVISO_LEGAL,
    )
    p.add_argument("--versao", action="version", version=f"ela_preditivo {__version__}")
    sub = p.add_subparsers(dest="comando", required=True)

    g = sub.add_parser("gerar-cenarios", help="gera os VCFs sintéticos dos 5 cenários familiares")
    g.add_argument("--saida", default="data/sinteticos")
    g.add_argument("--seed", type=int, default=2026)
    g.add_argument("--sem-ruido", action="store_true")

    e = sub.add_parser("executar", help="executa as três camadas para um casal (VCF materno + paterno)")
    e.add_argument("--vcf-mae", default=None)
    e.add_argument("--vcf-pai", default=None)
    e.add_argument(
        "--familiar",
        action="append",
        default=None,
        metavar="PARENTESCO=ARQUIVO",
        help="VCF de um parente, quando o genitor não tiver material: PARENTESCO em {mae, pai, avo_materna, "
        "avo_materno, avo_paterna, avo_paterno, tio_materno, tio_paterno}. Pode repetir. Com --familiar, a "
        "linhagem sem genitor é reconstruída marginalizando o genótipo não observado dele (τ = dosagem/4)",
    )
    e.add_argument(
        "--sexo", choices=["M", "F"], default=None, help="sexo do descendente (efeito documentado só para C9orf72)"
    )
    e.add_argument(
        "--idade-atual", type=_idade, default=None, help="idade atual do descendente sem sintomas (condiciona o risco)"
    )
    e.add_argument("--n", type=_inteiro_positivo, default=10_000)
    e.add_argument("--seed", type=int, default=42)
    e.add_argument("--motor", choices=["pymc", "numpy"], default="pymc")
    e.add_argument("--saida", required=True)
    e.add_argument("--config", default=None, help="YAML de parâmetros (padrão: config/parametros_literatura.yaml)")
    e.add_argument("--tabela-variantes", default=None, help="CSV de anotação (padrão: data/variantes_curadas.csv)")
    e.add_argument("--horizonte", type=float, default=None)
    e.add_argument("--rotulo", default="")
    e.add_argument("--sem-figuras", action="store_true")
    e.add_argument(
        "--c9orf72-mae",
        type=int,
        nargs="+",
        default=None,
        metavar="REP",
        help="laudo do C9orf72 da mãe: nº de repetições GGGGCC do maior alelo (ou dos dois alelos). A expansão não é lida do VCF (TCC 4.2.1)",
    )
    e.add_argument("--c9orf72-pai", type=int, nargs="+", default=None, metavar="REP", help="idem para o pai")
    e.add_argument(
        "--amostra-mae", default=None, help="nome da amostra no VCF materno, se multiamostra (padrão: a primeira)"
    )
    e.add_argument("--amostra-pai", default=None, help="idem para o VCF paterno")
    _arg_base(e)

    a = sub.add_parser(
        "avaliar", help="estabilidade, tempo, coerência, calibração e sensibilidade nos cenários sintéticos"
    )
    a.add_argument("--dir-cenarios", default="data/sinteticos")
    a.add_argument("--saida", required=True)
    a.add_argument("--cenarios", nargs="+", type=int, default=None)
    a.add_argument("--n", nargs="+", type=_inteiro_positivo, default=[1_000, 10_000, 100_000])
    a.add_argument("--repeticoes", type=int, default=30)
    a.add_argument("--seed", type=int, default=1000)
    a.add_argument("--sexo", choices=["M", "F"], default="F")
    a.add_argument("--n-coerencia", type=int, default=10_000)
    a.add_argument("--config", default=None)
    _arg_base(a)

    t = sub.add_parser(
        "tudo",
        help="gera cenários, executa os 5 (dois sexos), avalia, valida, compara com o Cox e escreve o índice",
    )
    t.add_argument("--saida", default="resultados")
    t.add_argument("--seed", type=int, default=42)
    t.add_argument("--n", type=_inteiro_positivo, default=10_000)
    t.add_argument("--ns", nargs="+", type=_inteiro_positivo, default=[1_000, 10_000, 100_000])
    t.add_argument("--repeticoes", type=int, default=30)
    t.add_argument("--motor", choices=["pymc", "numpy"], default="pymc")
    t.add_argument("--config", default=None)
    t.add_argument("--idade-atual", type=_idade, default=30.0)
    _arg_base(t)

    x = sub.add_parser(
        "comparar-cox",
        help="ajusta o modelo de Cox na coorte sintética do casal e compara com o modelo de cura mista",
    )
    x.add_argument("--vcf-mae", required=True)
    x.add_argument("--vcf-pai", required=True)
    x.add_argument("--saida", required=True)
    x.add_argument("--sexo", choices=["M", "F"], default="F")
    x.add_argument("--n", type=_inteiro_positivo, default=30_000, help="fecundações simuladas na coorte de regressão")
    x.add_argument("--seed", type=int, default=42)
    x.add_argument("--horizonte", type=float, default=None)
    x.add_argument("--config", default=None)
    x.add_argument("--tabela-variantes", default=None)
    x.add_argument("--c9orf72-mae", type=int, nargs="+", default=None, metavar="REP")
    x.add_argument("--c9orf72-pai", type=int, nargs="+", default=None, metavar="REP")
    x.add_argument("--sem-figuras", action="store_true")
    _arg_base(x)

    v = sub.add_parser(
        "validar",
        help="validação estatística em coorte sintética de famílias: calibração, discriminação, erro de idade, "
        "cobertura dos intervalos, divergência das curvas e robustez a erros de entrada",
    )
    v.add_argument("--saida", required=True)
    v.add_argument("--n", type=_inteiro_positivo, default=20_000, help="descendentes na coorte de validação")
    v.add_argument("--sexo", choices=["M", "F"], default="F")
    v.add_argument("--seed", type=int, default=20261123)
    v.add_argument("--repeticoes-cobertura", type=int, default=2_000)
    v.add_argument("--repeticoes-robustez", type=int, default=300)
    v.add_argument(
        "--horizontes",
        nargs="+",
        type=float,
        default=[50.0, 60.0, 70.0, 90.0],
        help="idades em que o Brier Score e a curva de calibração são avaliados",
    )
    v.add_argument("--config", default=None)
    v.add_argument("--sem-figuras", action="store_true")

    i = sub.add_parser(
        "interface",
        help="sobe a interface web de tela única (upload do CSV do paciente e dos VCFs materno e paterno)",
    )
    i.add_argument("--host", default="127.0.0.1", help="endereço de escuta (padrão: só a própria máquina)")
    i.add_argument("--porta", type=int, default=8000)
    i.add_argument(
        "--n", type=_inteiro_positivo, default=10_000, help="simulações por análise (igual ao padrão de 'executar')"
    )
    i.add_argument("--seed", type=int, default=42)
    i.add_argument("--motor", choices=["pymc", "numpy"], default="pymc")
    i.add_argument(
        "--execucoes",
        default=None,
        metavar="DIR",
        help="pasta onde cada análise grava relatório, tabelas e figuras (padrão: pasta temporária da sessão)",
    )
    i.add_argument("--debug", action="store_true")
    _arg_base(i)

    u = sub.add_parser(
        "atualizar-base",
        help="registra a versão da base ClinVar (release, sha256, instantâneo) e mostra o que mudou desde a anterior",
    )
    u.add_argument(
        "--base",
        default=None,
        metavar="ARQUIVO",
        help="base local a registrar (padrão: a encontrada em ELA_DADOS_BRUTOS ou dados_reais/)",
    )
    u.add_argument(
        "--baixar",
        action="store_true",
        help="antes, baixa a release mensal do ClinVar (VCF GRCh38 do NCBI) filtrada aos quatro genes para dados_reais/",
    )
    u.add_argument(
        "--release",
        default=None,
        metavar="AAAA-MM-DD",
        help="release a baixar (padrão: a mais recente) ou rótulo de uma base local sem data no nome/cabeçalho",
    )
    u.add_argument(
        "--registro", default=None, metavar="DIR", help="pasta do registro de versões (padrão: dados_reais/versoes)"
    )
    u.add_argument(
        "--destino", default=None, metavar="DIR", help="pasta onde o download é gravado (padrão: dados_reais/)"
    )
    u.add_argument("--listar", action="store_true", help="só lista as versões registradas")
    return p


def _arg_base(sp: argparse.ArgumentParser) -> None:
    g = sp.add_mutually_exclusive_group()
    g.add_argument(
        "--base-clinvar",
        default=None,
        metavar="ARQUIVO",
        help="base real do ClinVar dos quatro genes (base_consolidada_ela.csv, clinvar_ela_4genes.csv/.vcf ou variant_summary.txt). "
        "Padrão: procura em ELA_DADOS_BRUTOS ou em dados_reais/ na raiz do repositório",
    )
    g.add_argument(
        "--so-tabela-curada", action="store_true", help="ignora a base real e anota só com data/variantes_curadas.csv"
    )


def _base(args):
    return False if getattr(args, "so_tabela_curada", False) else getattr(args, "base_clinvar", None)


def _familiares(args) -> list[dict] | None:
    """--familiar PARENTESCO=ARQUIVO (repetível) -> lista que `pipeline.executar` entende."""
    itens = getattr(args, "familiar", None)
    if not itens:
        return None
    from .linhagem import PARENTESCOS

    saida, laudo = [], _laudo(args) or {}
    for item in itens:
        if "=" not in item:
            raise SystemExit(f"--familiar espera PARENTESCO=ARQUIVO; recebido: {item!r}")
        parentesco, caminho = item.split("=", 1)
        parentesco = parentesco.strip()
        if parentesco not in PARENTESCOS:
            raise SystemExit(
                f"parentesco desconhecido em --familiar: {parentesco!r}; aceitos: {', '.join(sorted(PARENTESCOS))}"
            )
        saida.append({"parentesco": parentesco, "vcf": caminho.strip(), "laudo_c9orf72": laudo.get(parentesco)})
    return saida


def _laudo(args) -> dict | None:
    laudo = {}
    for lado in ("mae", "pai"):
        v = getattr(args, f"c9orf72_{lado}", None)
        if v:
            laudo[lado] = v[0] if len(v) == 1 else tuple(v)
    return laudo or None


def main(argv=None) -> int:
    args = construir_parser().parse_args(argv)
    try:
        return _despachar(args)
    except (ValueError, FileNotFoundError) as exc:
        # entrada recusada (arquivo, montagem, laudo, idade, parâmetros): basta a mensagem, sem o rastro do Python
        print(f"erro: {exc}", file=sys.stderr)
        return 1


def _despachar(args) -> int:
    from . import cenarios, pipeline

    if args.comando == "gerar-cenarios":
        df = cenarios.gerar_cenarios(args.saida, seed=args.seed, incluir_ruido=not args.sem_ruido)
        print(df.to_string(index=False))
        print(f"\n{len(df) * 2} VCFs sintéticos em {args.saida}")
    elif args.comando == "executar":
        familiares = _familiares(args)
        if not familiares and not (args.vcf_mae and args.vcf_pai):
            raise SystemExit("informe --vcf-mae e --vcf-pai, ou um ou mais --familiar PARENTESCO=ARQUIVO")
        r = pipeline.executar(
            args.vcf_mae,
            args.vcf_pai,
            args.saida,
            sexo=args.sexo,
            idade_atual=args.idade_atual,
            n=args.n,
            seed=args.seed,
            motor=args.motor,
            config=args.config,
            tabela_variantes=args.tabela_variantes,
            horizonte=args.horizonte,
            rotulo=args.rotulo,
            figuras=not args.sem_figuras,
            laudo_c9orf72=_laudo(args),
            base_clinvar=_base(args),
            amostra_mae=args.amostra_mae,
            amostra_pai=args.amostra_pai,
            familiares=familiares,
        )
        print(f"Relatório: {r['relatorio']}")
        if r["res"] is not None:
            print(
                r["resumo"][
                    [
                        "variante",
                        "heranca",
                        "p_portador_exato",
                        "p_portador_mc",
                        "p_manifesta_exato",
                        "p_manifesta_mc",
                        "idade_mediana_mc",
                    ]
                ].to_string(index=False)
            )
        else:
            print("Nenhum lócus de risco encontrado (ver relatório).")
        print(f"\n{AVISO_LEGAL}")
    elif args.comando == "avaliar":
        r = pipeline.avaliar(
            args.dir_cenarios,
            args.saida,
            numeros=args.cenarios,
            ns=tuple(args.n),
            repeticoes=args.repeticoes,
            seed=args.seed,
            sexo=args.sexo,
            n_coerencia=args.n_coerencia,
            config=args.config,
            base_clinvar=_base(args),
        )
        print(f"Relatório: {r['relatorio']}")
        print(
            r["estabilidade"][["cenario", "n", "p_manifesta_qualquer_dp", "ep_teorico", "razao_dp_ep"]].to_string(
                index=False
            )
        )
    elif args.comando == "tudo":
        r = pipeline.tudo(
            args.saida,
            seed=args.seed,
            n=args.n,
            ns=tuple(args.ns),
            repeticoes=args.repeticoes,
            motor=args.motor,
            config=args.config,
            idade_atual=args.idade_atual,
            base_clinvar=_base(args),
        )
        print(f"Índice: {r['saida'] / 'README.md'}")
    elif args.comando == "comparar-cox":
        r = pipeline.comparar_cox(
            args.vcf_mae,
            args.vcf_pai,
            args.saida,
            sexo=args.sexo,
            n=args.n,
            seed=args.seed,
            config=args.config,
            tabela_variantes=args.tabela_variantes,
            horizonte=args.horizonte,
            laudo_c9orf72=_laudo(args),
            base_clinvar=_base(args),
            figuras=not args.sem_figuras,
        )
        print(f"Relatório: {r['relatorio']}")
        print(
            r["coeficientes"][
                ["covariavel", "razao_de_riscos_hr", "hr_ic95_inf", "hr_ic95_sup", "valor_p", "estimavel"]
            ].to_string(index=False)
        )
        print(
            r["riscos_proporcionais"][["covariavel", "valor_p", "hipotese_de_riscos_proporcionais"]].to_string(
                index=False
            )
        )
        print(f"\n{AVISO_LEGAL}")
    elif args.comando == "validar":
        r = pipeline.validar(
            args.saida,
            n=args.n,
            sexo=args.sexo,
            seed=args.seed,
            repeticoes_cobertura=args.repeticoes_cobertura,
            repeticoes_robustez=args.repeticoes_robustez,
            taus=tuple(args.horizontes),
            config=args.config,
            figuras=not args.sem_figuras,
        )
        print(f"Relatório: {r['relatorio']}")
        print(r["brier"][["tau", "brier", "brier_modelo_nulo", "escore_de_habilidade_ipa"]].to_string(index=False))
        print(r["discriminacao_global"][["metrica", "valor"]].to_string(index=False))
        print(f"\n{AVISO_LEGAL}")
    elif args.comando == "interface":
        from .interface import servir

        servir(
            host=args.host,
            porta=args.porta,
            debug=args.debug,
            raiz_execucoes=args.execucoes,
            base_clinvar=_base(args),
            n=args.n,
            seed=args.seed,
            motor=args.motor,
        )
    elif args.comando == "atualizar-base":
        from . import anotacao, atualizacao

        if args.listar:
            versoes = atualizacao.carregar_registro(args.registro)
            print(
                "\n".join(
                    f"{v['release']}  {v['arquivo']}  sha256 {v['sha256'][:12]}  {v['n_variantes']} variantes  registrado em {v['registrado_em']}"
                    for v in versoes
                )
                or "nenhuma versão registrada"
            )
            return 0
        base = args.base
        if args.baixar:
            d = atualizacao.baixar_clinvar(release=args.release, destino=args.destino)
            base = d["arquivo"]
            print(f"Baixado: {base} (release {d['release']}; {d['n_registros']} registros dos genes-alvo)")
        if base is None:
            base = anotacao.localizar_base_real()
            if base is None:
                print(
                    "nenhuma base encontrada em ELA_DADOS_BRUTOS/dados_reais; informe --base ARQUIVO ou use --baixar",
                    file=sys.stderr,
                )
                return 2
        r = atualizacao.atualizar(base, diretorio=args.registro, release=(None if args.baixar else args.release))
        print(atualizacao.resumo_texto(r))
        print(f"\n{AVISO_LEGAL}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
