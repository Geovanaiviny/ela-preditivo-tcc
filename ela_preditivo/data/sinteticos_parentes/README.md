# VCFs sintéticos para testar a análise sem o exame de um genitor

Nenhum arquivo vem de uma pessoa: os VCFs são sintéticos, no mesmo formato dos cenários de `../sinteticos/`.
Servem para testar, pela interface ou por `--familiar`, os casos em que um genitor não tem VCF (seção 5.2 do README).

| Arquivos VCF | Parentesco a declarar | CSV do paciente | O que representa | Resultado esperado |
| --- | --- | --- | --- | --- |
| `parentes_1_mae.vcf` e `parentes_1_avo_paterna.vcf` | mãe e avó paterna | `parentes_1_paciente.csv` (homem de 36 anos; laudo normal, de 23 repetições, na mãe e na avó) | pai sem exame; avó paterna heterozigota para SOD1 p.Ala5Val | transmissão de 25 % e risco vitalício de 13,5 % |
| `casal_1_mae.vcf` | mãe | `casal_1_paciente.csv` (futuro filho; laudo de 45 repetições na mãe) | mãe com expansão no C9orf72; pai sem exame | transmissão de 50 % e risco vitalício de 16,6 %, com aviso de que a linhagem paterna não foi avaliada |

Cada caso tem o seu CSV do paciente pronto, com nome, sexo, idade e o laudo do C9orf72. Os nomes são fictícios.

Pela linha de comando:

```bash
ela-preditivo executar --familiar mae=ela_preditivo/data/sinteticos_parentes/parentes_1_mae.vcf \
                       --familiar avo_paterna=ela_preditivo/data/sinteticos_parentes/parentes_1_avo_paterna.vcf \
                       --sexo M --idade-atual 36 --saida resultados/parentes_1
```
