# VCFs sintéticos para testar a análise sem o exame de um genitor

Nenhum arquivo vem de uma pessoa: os três são sintéticos, no mesmo formato dos cenários de `../sinteticos/`.
Servem para testar, pela interface ou por `--familiar`, os casos em que um genitor não tem VCF (seção 5.2 do README).

| Arquivos | Parentesco a declarar | Laudo do C9orf72 | O que representa | Resultado esperado |
| --- | --- | --- | --- | --- |
| `parentes_1_mae.vcf` e `parentes_1_avo_paterna.vcf` | mãe e avó paterna | nenhum | pai sem exame; avó paterna heterozigota para SOD1 p.Ala5Val | transmissão de 25 % e risco vitalício de 13,5 % |
| `casal_1_mae.vcf` | mãe | 45 repetições na mãe | mãe com expansão no C9orf72; pai sem exame | transmissão de 50 % e risco vitalício de 16,6 %, com aviso de que a linhagem paterna não foi avaliada |

O CSV do paciente pode ser o de `../paciente_exemplo.csv`. No primeiro caso, apague o `45` da coluna `c9orf72_mae`.

Pela linha de comando:

```bash
ela-preditivo executar --familiar mae=ela_preditivo/data/sinteticos_parentes/parentes_1_mae.vcf \
                       --familiar avo_paterna=ela_preditivo/data/sinteticos_parentes/parentes_1_avo_paterna.vcf \
                       --sexo F --idade-atual 30 --saida resultados/parentes_1
```
