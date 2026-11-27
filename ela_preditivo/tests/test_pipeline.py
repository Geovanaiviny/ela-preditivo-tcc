import json
from pathlib import Path

import pytest

from ela_preditivo import cli, pipeline


def test_executar_cenario_3_completo(dir_cenarios, tmp_path):
    r = pipeline.executar(
        dir_cenarios / "cenario_3_mae.vcf",
        dir_cenarios / "cenario_3_pai.vcf",
        tmp_path / "c3",
        sexo="F",
        idade_atual=30,
        n=1500,
        seed=5,
        motor="pymc",
        rotulo="teste",
        laudo_c9orf72={"mae": 45},
        base_clinvar=False,
    )
    assert r["res"] is not None and len(r["loci"]) == 2
    assert (tmp_path / "c3" / "relatorio.md").exists() and (tmp_path / "c3" / "metadados.json").exists()
    meta = json.loads((tmp_path / "c3" / "metadados.json").read_text(encoding="utf-8"))
    assert meta["seed"] == 5 and meta["n"] == 1500 and "aviso_legal" in meta and len(meta["loci"]) == 2
    assert meta["laudo_c9orf72"] == {"mae": 45} and meta["montagem"] == {"mae": "GRCh38", "pai": "GRCh38"}
    assert (
        meta["base_anotacao"]["base_real"] is None and meta["indicadores_qualidade"]["mae"]["montagem_coerente"] is True
    )
    nomes = {t["nome"] for t in r["tabelas"]}
    assert {
        "tabela_01_variantes_anotadas",
        "tabela_01b_vetor_dosagem",
        "tabela_02_aderencia",
        "tabela_03_risco_vitalicio",
        "tabela_04_risco_condicional",
        "tabela_04b_risco_condicional_km",
        "tabela_07_recuperacao_lifelines",
        "tabela_10_kaplan_meier",
    } <= nomes
    assert len(r["figuras"]) == 5 and all(Path(f["png"]).stat().st_size > 10_000 for f in r["figuras"])
    texto = (tmp_path / "c3" / "relatorio.md").read_text(encoding="utf-8")
    assert (
        "AVISO" in texto
        and "Combinado" in texto
        and "N = 1.500" in texto
        and "Qualidade dos dados" in texto
        and "laudo do C9orf72: mae: 45" in texto
    )


def test_executar_sem_locus_de_risco(dir_cenarios, tmp_path):
    # mãe do cenário 1 × mãe do cenário 1: só variantes 0/0, benigna e não anotadas
    r = pipeline.executar(
        dir_cenarios / "cenario_1_mae.vcf",
        dir_cenarios / "cenario_1_mae.vcf",
        tmp_path / "vazio",
        n=500,
        motor="numpy",
        figuras=False,
        base_clinvar=False,
    )
    assert r["res"] is None and r["vetor"].empty
    assert "Nenhum lócus de risco" in (tmp_path / "vazio" / "relatorio.md").read_text(encoding="utf-8")


def test_cli_gerar_e_executar(tmp_path, capsys):
    assert cli.main(["gerar-cenarios", "--saida", str(tmp_path / "s"), "--seed", "1"]) == 0
    assert (
        cli.main(
            [
                "executar",
                "--vcf-mae",
                str(tmp_path / "s" / "cenario_4_mae.vcf"),
                "--vcf-pai",
                str(tmp_path / "s" / "cenario_4_pai.vcf"),
                "--saida",
                str(tmp_path / "c4"),
                "--n",
                "800",
                "--motor",
                "numpy",
                "--sem-figuras",
                "--so-tabela-curada",
            ]
        )
        == 0
    )
    out = capsys.readouterr().out
    assert "recessiva" in out and "AVISO" in out
    # laudo do C9orf72 pela CLI, com dois alelos
    assert (
        cli.main(
            [
                "executar",
                "--vcf-mae",
                str(tmp_path / "s" / "cenario_2_mae.vcf"),
                "--vcf-pai",
                str(tmp_path / "s" / "cenario_2_pai.vcf"),
                "--saida",
                str(tmp_path / "c2"),
                "--n",
                "800",
                "--motor",
                "numpy",
                "--sem-figuras",
                "--so-tabela-curada",
                "--c9orf72-mae",
                "2",
                "45",
            ]
        )
        == 0
    )
    assert "C9orf72" in capsys.readouterr().out
    assert json.loads((tmp_path / "c2" / "metadados.json").read_text(encoding="utf-8"))["laudo_c9orf72"] == {
        "mae": [2, 45]
    }


def test_avaliar_reduzido(dir_cenarios, tmp_path):
    r = pipeline.avaliar(
        dir_cenarios,
        tmp_path / "av",
        numeros=[4],
        ns=(500, 1000),
        repeticoes=3,
        seed=3,
        n_coerencia=1500,
        base_clinvar=False,
    )
    assert set(r["estabilidade"].n) == {500, 1000} and r["pulados"] == []
    assert {
        "tabela_05_estabilidade",
        "tabela_06_calibracao",
        "tabela_07_coerencia",
        "tabela_08_tempos",
        "tabela_09_sensibilidade",
    } <= {t["nome"] for t in r["tabelas"]}
    assert len(r["figuras"]) == 3
    # item B7: a faixa 60–75 só é comparada com o risco combinado, e o relatório diz que não é critério de aprovação
    assert "pico_em_60_75" not in r["coerencia"].columns and (r["coerencia"].variante == "qualquer lócus").sum() == 1
    texto = (tmp_path / "av" / "relatorio.md").read_text(encoding="utf-8")
    assert "não critério de aprovação" in texto and "pico_combinado_na_faixa_60_75" in texto
    # item A5: metadados registram a limpeza da pasta
    assert "saida_limpa" in json.loads((tmp_path / "av" / "metadados.json").read_text(encoding="utf-8"))


def test_executar_com_um_genitor_sem_registros(dir_cenarios, tmp_path, vcf_minimo):
    """VCF válido só com o cabeçalho: esse genitor entra com dosagem 0 e a execução segue até o fim."""
    mae = vcf_minimo(tmp_path / "mae_vazia.vcf", "MAE", [])
    r = pipeline.executar(
        mae,
        dir_cenarios / "cenario_1_pai.vcf",
        tmp_path / "s",
        n=500,
        motor="numpy",
        figuras=False,
        base_clinvar=False,
    )
    assert r["res"] is not None and r["resumo"].p_portador_exato.iloc[0] == pytest.approx(0.5)
    texto = (tmp_path / "s" / "relatorio.md").read_text(encoding="utf-8")
    assert "0/0 registros aprovados (—)" in texto and "nan%" not in texto
    # os dois genitores sem registros: nenhum lócus, e o relatório é escrito normalmente
    pai = vcf_minimo(tmp_path / "pai_vazio.vcf", "PAI", [])
    r2 = pipeline.executar(mae, pai, tmp_path / "s2", n=500, motor="numpy", figuras=False, base_clinvar=False)
    assert r2["res"] is None and r2["vetor"].empty
    assert "Nenhum lócus de risco" in (tmp_path / "s2" / "relatorio.md").read_text(encoding="utf-8")


def test_locus_recessivo_com_um_so_genitor_portador(dir_cenarios, tmp_path):
    """SOD1 p.Asp91Ala (recessiva) em heterozigose num só genitor: P(portador) = 0. Sem manifestação simulada não há
    idade de início a relatar, e o texto diz isso em vez de imprimir um número inexistente."""
    r = pipeline.executar(
        dir_cenarios / "cenario_4_mae.vcf",
        dir_cenarios / "cenario_1_mae.vcf",  # sem o registro do lócus
        tmp_path / "rec",
        n=500,
        motor="numpy",
        figuras=False,
        base_clinvar=False,
    )
    assert r["resumo"].heranca.iloc[0] == "recessiva" and r["resumo"].p_portador_exato.iloc[0] == 0.0
    assert r["combinado"]["p_manifesta_qualquer_exato"] == 0.0
    resultado = (tmp_path / "rec" / "relatorio.md").read_text(encoding="utf-8").split("## Resultado")[1].split("##")[0]
    assert "nan" not in resultado
    assert "sem manifestação simulada" in resultado and "nenhuma manifestação simulada" in resultado


def test_idade_atual_e_n_fora_da_faixa_sao_recusados(dir_cenarios, tmp_path):
    saida = tmp_path / "s"
    saida.mkdir()
    (saida / "relatorio.md").write_text("execução anterior", encoding="utf-8")
    for idade in (-1, 91):
        with pytest.raises(ValueError, match="fora da faixa"):
            pipeline.executar(
                dir_cenarios / "cenario_1_mae.vcf",
                dir_cenarios / "cenario_1_pai.vcf",
                saida,
                idade_atual=idade,
                n=300,
                motor="numpy",
                figuras=False,
                base_clinvar=False,
            )
    # a recusa vem antes de a pasta de saída ser limpa
    assert (saida / "relatorio.md").read_text(encoding="utf-8") == "execução anterior"
    base = ["executar", "--vcf-mae", "a.vcf", "--vcf-pai", "b.vcf", "--saida", str(tmp_path / "c")]
    for extra in (["--idade-atual", "-5"], ["--n", "0"]):
        with pytest.raises(SystemExit):
            cli.construir_parser().parse_args(base + extra)
    assert cli.construir_parser().parse_args(base + ["--idade-atual", "0", "--n", "1"]).idade_atual == 0.0


def test_execucao_recusada_nao_deixa_pasta_de_saida(dir_cenarios, tmp_path):
    """Arquivo ausente, montagem errada ou laudo inválido: a recusa vem antes de qualquer gravação."""
    mae, pai = dir_cenarios / "cenario_3_mae.vcf", dir_cenarios / "cenario_3_pai.vcf"
    grch37 = tmp_path / "grch37.vcf"
    grch37.write_text(mae.read_text(encoding="utf-8").replace("GRCh38", "GRCh37"), encoding="utf-8")
    casos = {
        "ausente": dict(vcf_mae=tmp_path / "nao_existe.vcf", erro=FileNotFoundError, trecho="não encontrado"),
        "montagem": dict(vcf_mae=grch37, erro=ValueError, trecho="GRCh37"),
        "laudo": dict(vcf_mae=mae, laudo_c9orf72={"mae": [2, 45, 60]}, erro=ValueError, trecho="no máximo 2 alelos"),
    }
    for nome, caso in casos.items():
        saida = tmp_path / nome
        with pytest.raises(caso["erro"], match=caso["trecho"]):
            pipeline.executar(
                caso["vcf_mae"],
                pai,
                saida,
                sexo="F",
                idade_atual=30,
                n=300,
                motor="numpy",
                figuras=False,
                laudo_c9orf72=caso.get("laudo_c9orf72"),
                base_clinvar=False,
            )
        assert not saida.exists(), nome


def test_cli_mostra_a_entrada_recusada_em_uma_linha(dir_cenarios, tmp_path, capsys):
    argumentos = [
        "--vcf-pai",
        str(dir_cenarios / "cenario_1_pai.vcf"),
        "--n",
        "300",
        "--motor",
        "numpy",
        "--so-tabela-curada",
    ]
    recusas = {
        "arquivo VCF não encontrado": [
            "--vcf-mae",
            str(tmp_path / "nao_existe.vcf"),
            "--sexo",
            "F",
            "--idade-atual",
            "30",
        ],
        "fora da faixa do modelo": [
            "--vcf-mae",
            str(dir_cenarios / "cenario_1_mae.vcf"),
            "--sexo",
            "F",
            "--idade-atual",
            "95",
        ],
    }
    for trecho, extra in recusas.items():
        codigo = cli.main(["executar", *extra, *argumentos, "--saida", str(tmp_path / "recusada")])
        erro = capsys.readouterr().err
        assert codigo == 1
        assert erro.startswith("erro: ") and trecho in erro
        assert "Traceback" not in erro and len(erro.strip().splitlines()) == 1
        assert not (tmp_path / "recusada").exists()
