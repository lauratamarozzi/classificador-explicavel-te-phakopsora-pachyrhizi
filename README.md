# Classificador explicável de elementos de transposição de *Phakopsora pachyrhizi*

Código e resultados do Trabalho de Conclusão de Curso "Caracterização de elementos de transposição do fungo *Phakopsora pachyrhizi*" (Ciência da Computação, Universidade Estadual de Londrina).
Autora: Laura Tamarozzi. Orientador: Prof. Dr. Daniel dos Santos Kaster.

O trabalho compara elementos de transposição (TEs) com genes não TE (controle) do isolado K8108, identifica k-mers diferenciais com subtração de frequências relativas e teste exato de Fisher com correção por FDR, e treina um Random Forest sobre atributos extraídos pelo Geno-FE.
O resultado reportado no TCC é acurácia balanceada de 97,70 ± 0,28 (média e desvio padrão de 5 repetições).

## Etapas e scripts

Os scripts ficam em `laboratorio/` e seguem a ordem da Tabela 4 do TCC.

| Etapa | Script | Função |
|---|---|---|
| 1 | `analise_exploratoria/limpeza/limpar_dados.py` | Filtra os TEs por família e tamanho e seleciona os genes não TE |
| 2 | `analise_exploratoria/dividir_tes_regioes.py` | Divide cada TE em cabeça, meio e fim |
| 3 | `analise_exploratoria/balancear_volume_te.py` | Junta os fragmentos de TE (5.871) e subamostra o controle até o volume dos TEs |
| 4 | `analise_exploratoria/subtracao_grafos_v3.py` | Subtração bidirecional de frequências relativas de k-mers (k=15) |
| 5 | `analise_exploratoria/analisar_prevalencia_kmers.py` | Prevalência de k-mers de interesse nos TEs |
| 6 | `analise_exploratoria/teste_fisher_fdr.py` | Teste exato de Fisher com FDR de Benjamini-Hochberg |
| Geno-FE | [Geno-FE](https://github.com/eppou/Geno-FE) (repositório de Marcos Vinicius Pretti Dias) | Gera a matriz de atributos (301 atributos em 7 famílias) usada nas etapas 7 e 8; repositório independente, fora deste |
| 7 | `extracao_persistente.py` | Extração de atributos com background e k-mers persistidos |
| 8 | `classificador_random_forest.py` | Random Forest, 300 árvores, `class_weight="balanced"`, divisão 70/15/15, seeds 42 a 46 |

`common.py` e `graficos_classificador.py` são módulos de apoio das etapas 7 e 8.

## Controle completo e controle balanceado

Os resultados do TCC (k=15, 620.481 k-mers testados) usam o controle completo, `K8108_genes_nao_TEs.fasta` (15.288 sequências).
Em `subtracao_grafos_v3.py`, a opção `CONTROLE_BALANCEADO = False` seleciona esse arquivo.
O controle balanceado (9.601 sequências, mesmo volume em pb dos TEs, seed 42), gerado na etapa 3, foi usado nas execuções exploratórias com k=20 e k=30.

## Escolha de k=15

Foram executados também k=20 e k=30. Quanto maior o k, mais específica fica cada sequência e menor a quantidade de informação aproveitável, o que justifica a escolha de k=15.

| k | k-mers em `kmers_completo_k{k}.csv.gz` | Controle usado |
|---|---|---|
| 15 | 620.481 | completo |
| 20 | 474.228 | balanceado |
| 30 | 420.497 | balanceado |

Os gráficos correspondentes estão em `resultados/graficos/` (sufixos `_k15`, `_k20` e `_k30`).

## Como executar

Python 3.13. Dependências: `pip install -r requirements.txt` (scikit-learn fixado em 1.7.2, versão usada no TCC).
Executar a partir da raiz do repositório, nesta ordem:

```
python laboratorio/analise_exploratoria/limpeza/limpar_dados.py
python laboratorio/analise_exploratoria/dividir_tes_regioes.py
python laboratorio/analise_exploratoria/balancear_volume_te.py
python laboratorio/analise_exploratoria/subtracao_grafos_v3.py
python laboratorio/analise_exploratoria/analisar_prevalencia_kmers.py
python laboratorio/analise_exploratoria/teste_fisher_fdr.py
```

Os arquivos de entrada esperados são `dados_originais/K8108_TEs_anotados.fa` e `dados_originais/K8108_nao_TEs_genes.fna`.

As etapas 7 e 8 dependem do [Geno-FE](https://github.com/eppou/Geno-FE) (Marcos Vinicius Pretti Dias), que não faz parte deste repositório.
Para executá-las, copie a pasta `laboratorio/` para a raiz do Geno-FE (onde estão `core/`, `background/` e `layers/`), gere as features com `core/run_pipeline.py` e rode `python laboratorio/classificador_random_forest.py`.

## Reprodutibilidade

Com os dados originais, as etapas 1 a 6 regeneram exatamente os arquivos usados no TCC: FASTAs limpos, regiões, FASTAs balanceados, `kmers_completo_k15.csv` (620.481 k-mers), contagens do teste de Fisher (433.725 significativos e 426.609 candidatos fortes) e prevalência.
O Random Forest, executado com scikit-learn 1.7.2 sobre a matriz de atributos do Geno-FE do TCC, reproduz as métricas de cada uma das 5 repetições (sementes 42 a 46) e as importâncias dos atributos.
Os resultados de k=15 usam o controle completo (15.288 sequências); os de k=20 e k=30 foram gerados com o controle balanceado (`CONTROLE_BALANCEADO = True` em `subtracao_grafos_v3.py`).

## Estrutura

```
laboratorio/            scripts do TCC
resultados/csv/         k-mers (k=15, 20 e 30) e resultados do teste de Fisher, em .csv.gz
resultados/graficos/    gráficos da subtração de k-mers e do teste de Fisher
resultados/prevalencia_kmers_interesse.csv
relatorios/             relatórios gerados pelos scripts
```

Os arquivos `.csv.gz` abrem diretamente com `pandas.read_csv`.

## Dados

Os dados genômicos do isolado K8108 pertencem aos provedores e não são distribuídos aqui (`dados_originais/` e `dados_limpos/` ficam fora do controle de versão).
