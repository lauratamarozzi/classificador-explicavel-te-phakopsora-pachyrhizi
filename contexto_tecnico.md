# Contexto técnico do projeto — IC Ferrugem Asiática
### Documento para colaboração com Marcos Zanon
**Autora:** Laura Tamarozzi — IC/UEL  
**Data:** julho de 2026

---

## 1. O problema

Classificação binária de sequências de DNA do fungo *Phakopsora pachyrhizi*
(agente da ferrugem asiática da soja) em dois grupos:

- **Classe 1 — TE:** Elementos de Transposição (sequências que se copiam e
  se movem dentro do genoma)
- **Classe 0 — Controle:** genes comuns (sequências codificantes normais)

O objetivo não é apenas classificar — é **explicar o raciocínio**, identificando
quais características estruturais do DNA distinguem um grupo do outro.
Por isso a exigência de interpretabilidade (XAI).

---

## 2. Os dados

### Arquivos originais (fornecidos pela Dra. Francismar — Embrapa Soja)

| Arquivo | Grupo | Sequências | Volume total | Comprimento médio |
|---|---|---|---|---|
| `K8108_TEs_anotados.fa` | TE | 2.249 | 12,0 M pb | 5.357 pb |
| `K8108_nao_TEs_genes.fna` | Controle | 18.216 | 18,4 M pb | 1.010 pb |

**Importante:** as sequências de TE não são amostras aleatórias do genoma.
São sequências consenso representativas de famílias de TEs — cada uma
representa uma família inteira, não uma cópia individual. Por isso há
apenas 2.249 sequências de TE apesar dos TEs ocuparem 93% do genoma.

### Arquivos após limpeza e pré-processamento

| Arquivo | Grupo | Sequências | Volume total | Comprimento médio |
|---|---|---|---|---|
| `K8108_TEs_limpos.fasta` | TE | 1.958 | 11,3 M pb | 5.800 pb |
| `K8108_genes_nao_TEs.fasta` | Controle | 15.288 | 17,9 M pb | 1.176 pb |

A limpeza removeu sequências com bases indefinidas (N) e menores que 100 pb.

### Arquivos após recorte e balanceamento

| Arquivo | Grupo | Sequências | Volume total | Comprimento médio |
|---|---|---|---|---|
| `K8108_TEs_balanceado.fasta` | TE (fragmentos) | 5.871 | 11,3 M pb | 1.934 pb |
| `K8108_genes_nao_TEs.fasta` | Controle | 15.288 | 17,9 M pb | 1.176 pb |

---

## 3. O que foi feito até agora

### Etapa 1 — Recorte das sequências de TE

Cada sequência de TE foi dividida em três regiões proporcionais: 5' (cabeça),
central (meio) e 3' (fim), com pontos de corte em n/3 e 2n/3.

**Motivação:** retrotransposons LTR como os Gypsy (dominantes nesse fungo)
têm estrutura tripartite — extremidades conservadas e corpo central variável.
O recorte também reduziu o comprimento médio de 5.800 pb para 1.934 pb,
aproximando do comprimento médio do Controle (1.176 pb).

### Etapa 2 — Balanceamento por volume em pares de base

Os fragmentos de TE foram selecionados aleatoriamente (semente = 42) até
que o volume total em pb se igualasse ao volume do Controle disponível.
Resultado: 5.871 fragmentos de TE com volume equivalente ao Controle.

**Observação para a etapa de AutoFE:** o balanceamento por volume resolve
o viés para a análise de k-mers. Para a etapa de classificação, será
necessário balanceamento por contagem de sequências (a razão atual é 1:2,6).
Quando a análise for por janelas de 15 pb deslizantes, a razão melhora para
aproximadamente 1:1,5 em número de janelas — a discutir com os orientadores.

### Etapa 3 — Extração de k-mers e subtração bidirecional

Para cada grupo, k-mers de tamanho k=15 foram extraídos com janela
deslizante passo 1. A frequência de cada k-mer foi normalizada pela
frequência relativa (contagem / total de k-mers do grupo) para eliminar
viés de volume.

Dois deltas foram calculados:
- `delta_TE = freq_TE - freq_Ctrl` (positivo = enriquecido em TE)
- `delta_Ctrl = freq_Ctrl - freq_TE` (positivo = enriquecido no Controle)

**Resultado:** 620.481 k-mers únicos com suporte mínimo de 5 ocorrências.

### Etapa 4 — Análise de prevalência

Para os k-mers de maior interesse, foi calculado:
- **n_seqs:** número de sequências distintas onde o k-mer aparece
- **γ = c_max / c_total:** percentual de concentração por cópia

K-mers com γ baixo e n_seqs alto indicam assinatura recorrente (≠ expansão
local em uma única sequência).

### Etapa 5 — Teste Exato de Fisher + FDR Benjamini-Hochberg

Para cada k-mer, montou-se uma tabela 2×2 (presente/ausente × TE/Controle)
e calculou-se a probabilidade de aquela distribuição ocorrer por acaso.
Com 620.481 testes simultâneos, aplicou-se correção FDR para controlar
falsos positivos.

Filtro adicional de **diversidade simbólica ≥ 3**: exclui k-mers com menos
de 3 nucleotídeos distintos (poli-A, AT-repeat etc.) que são
estatisticamente significativos mas ubíquos em genomas ricos em TEs.

**Resultado:** 426.609 k-mers candidatos fortes.

### Resultados exploratórios

**Grupo TE:** dominado por padrões de baixa complexidade como poli-A
(delta 0,513) e poli-T (delta 0,202). Também emergiu um cluster de 5
k-mers com o núcleo `TTTTATGTGCCCCA`, presente em mais de 60 sequências
independentes com γ < 6% — candidato a assinatura estrutural genuína,
possivelmente associada a terminais LTR ou TIR de uma subfamília específica.

**Grupo Controle:** dominado por repetições de trinucleotídeos como GAG,
TCA e AAC — correspondentes a repetições de códons de aminoácidos
(Glu-Glu, Ser-Ser etc.), consistentes com regiões codificantes de proteínas.