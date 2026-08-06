# Caracterização de Elementos de Transposição de *Phakopsora pachyrhizi*

**Iniciação Científica — Bacharelado em Ciência da Computação**  
Universidade Estadual de Londrina (UEL) — Departamento de Computação

**Autora:** Laura Tamarozzi  
**Orientador:** Prof. Dr. Daniel dos Santos Kaster  
**Co-orientadores:** Prof. Dr. Fabrício Martins Lopes · Prof. Dr. Matheus Henrique Pimenta Zanon  
**Colaboradora externa:** Dra. Francismar C. Marcelino-Guimarães (Embrapa Soja)

---

## Objetivo

Caracterizar computacionalmente os Elementos de Transposição (TEs) do isolado K8108 de *Phakopsora pachyrhizi* (agente da ferrugem asiática da soja) por meio de análise de k-mers, seleção estatística de atributos e classificação supervisionada comparativa (Random Forest vs. CNN 1D).

---

## Estrutura do Projeto

```
ic-analise-dados-ferrugem-asiatica/
│
├── dados_limpos/
│   ├── K8108_TEs_limpos.fasta            ← TEs brutos (anotados pelo REPET/LTRharvest)
│   ├── K8108_genes_nao_TEs.fasta         ← Controle (genes não-TE)
│   └── balanceado/
│       └── K8108_TEs_balanceado.fasta    ← TEs com volume em pb igual ao Controle
│
├── scripts/
│   ├── data_processing/                  ← Pipeline de k-mers e estatística
│   │   ├── dividir_tes_regioes.py
│   │   ├── balancear_volume_te.py
│   │   ├── subtracao_grafos_v3.py
│   │   ├── analisar_prevalencia_kmers.py
│   │   └── teste_fisher_fdr.py
│   │
│   └── machine_learning/                 ← Classificação supervisionada
│       └── comparacao_manual_vs_deep.py
│
└── resultados/
    ├── excel/
    │   └── features_kmers_v3_bidirecional.xlsx
    ├── csv/
    │   ├── kmers_completo_k15.csv
    │   ├── teste_fisher_resultados.csv
    │   └── teste_fisher_candidatos_fortes.csv
    ├── graficos/
    │   ├── vulcao_fisher.png
    │   ├── distribuicao_pvalores.png
    │   └── top20_kmers_candidato_forte.png
    └── machine_learning/
        ├── ml_manual/                    ← Resultados do Random Forest
        ├── ml_deep/                      ← Resultados da CNN 1D
        └── comparacao/                   ← Relatório comparativo
```

---

## ⚙️ Instalação

### Requisitos
- Python 3.11+
- ~2 GB de RAM livres (para o pipeline de k-mers)
- ~4 GB de RAM livres (para o pipeline de ML)

### Dependências

```bash
pip install biopython pandas numpy matplotlib scikit-learn tensorflow rich openpyxl scipy
```

---

## 🚀 Como Rodar — Ordem de Execução

Execute os scripts **nessa ordem** a partir da pasta `scripts/data_processing/`:

```bash
cd scripts/data_processing

# 1. Divide TEs em regiões estruturais (5', centro, 3')
python dividir_tes_regioes.py

# 2. Balanceia volume em pares de base (TE ≈ Controle em pb)
python balancear_volume_te.py

# 3. Extrai k-mers e calcula frequências relativas bidirecionais
python subtracao_grafos_v3.py

# 4. Analisa prevalência dos top k-mers por sequência
python analisar_prevalencia_kmers.py

# 5. Teste Exato de Fisher + correção FDR Benjamini-Hochberg
python teste_fisher_fdr.py
```

Em seguida, para a etapa de ML:

```bash
cd ../machine_learning
python comparacao_manual_vs_deep.py
```

---

## BALANCEAMENTO — Documentação Crítica

> **Este é o ponto metodológico mais importante do projeto.**  
> Há **dois tipos de desbalanceamento** com causas e correções distintas.
> Aplicar a correção errada na etapa errada invalida os resultados.

### Tipo 1 — Desbalanceamento por volume de nucleotídeos (pares de base)

**Causa:** TEs compõem 93% do genoma. O arquivo FASTA bruto de TEs tem muito mais pb do que o de Controle. Qualquer k-mer parece mais frequente em TEs simplesmente por haver mais DNA — mesmo sem enriquecimento biológico real.

**Onde ocorre:** na comparação de frequências de k-mers.

**Correção:**
- `balancear_volume_te.py` → subsamplea sequências de TE até igualar o volume em pb ao Controle
- `subtracao_grafos_v3.py` → usa frequência relativa (freq/total_kmers) em vez de contagem absoluta

**Resultado após correção:**

| Grupo    | Sequências | Volume (pb)  |
|----------|------------|--------------|
| TE       | 5.871      | ≈ 580 Mb     |
| Controle | 15.288     | ≈ 580 Mb     |
| **Razão**| **1 : 2,6**| **1 : 1** ✅ |

**Afeta:** `subtracao_grafos_v3.py` e `teste_fisher_fdr.py`  
**Não afeta:** etapa de ML (corrigida separadamente, veja abaixo)

---

### Tipo 2 — Desbalanceamento por contagem de sequências

**Causa:** Sequências de TE são muito mais longas (retrotransposons Gypsy > 10 kb) do que genes de Controle. O mesmo volume em pb resulta em muito menos sequências de TE. Após o balanceamento por pb, a razão de sequências é **1:2,6** (5.871 TE vs 15.288 Ctrl).

**Onde ocorre:** no treinamento de modelos de ML. Cada sequência é um **exemplo de treinamento** — o modelo não sabe que uma sequência de TE é mais longa.

**Sintoma observado:** sem correção, o Random Forest apresentou recall de TEs de apenas **31,7%** — classificando 802 de 1.174 TEs como Controle.

**Correção:** `comparacao_manual_vs_deep.py` → subsamplea aleatoriamente o Controle para igualar ao número de sequências de TE (undersampling, semente=42):

| Grupo    | Antes        | Depois (ML)  |
|----------|--------------|--------------|
| TE       | 5.871        | 5.871        |
| Controle | 15.288       | 5.871 ✅     |
| **Razão**| **1 : 2,6** ❌| **1 : 1** ✅ |

**Afeta:** exclusivamente `comparacao_manual_vs_deep.py`  
**Não afeta:** k-mers e Fisher (para eles, a correção correta é por volume, não por contagem)

---

### Resumo: qual correção em qual etapa

| Etapa                   | Correção correta              | Script responsável               |
|-------------------------|-------------------------------|----------------------------------|
| Extração de k-mers      | Por volume em pb              | `balancear_volume_te.py` + `subtracao_grafos_v3.py` |
| Teste Exato de Fisher   | Por volume em pb (herdado)    | `teste_fisher_fdr.py`            |
| Random Forest           | Por contagem de sequências    | `comparacao_manual_vs_deep.py`   |
| CNN 1D                  | Por contagem de sequências    | `comparacao_manual_vs_deep.py`   |

---

## Descrição dos Scripts

### `dividir_tes_regioes.py`
Divide cada sequência de TE em três regiões de tamanho proporcional: 5' (cabeça), central (meio) e 3' (fim). Sequências menores que 300 pb são descartadas.

**Motivação biológica:** LTRs e TIRs localizam-se nas extremidades dos TEs (mais conservados, reconhecidos pela maquinaria de transposição). O corpo central contém genes funcionais (gag, pol, integrase) e é mais variável.

---

### `balancear_volume_te.py`
Seleciona um subconjunto de sequências de TE de modo que o volume total em pares de base seja igual ao do arquivo de Controle. Usa semente fixa (42) para reprodutibilidade.

> **Atenção:** este script balanceia **volume em pb**, não número de sequências.
> O desbalanceamento por contagem de sequências é corrigido separadamente
> em `comparacao_manual_vs_deep.py`, exclusivamente para a etapa de ML.

---

### `subtracao_grafos_v3.py`
Extrai k-mers (k=15, janela deslizante step=1) e calcula frequências relativas bidirecionais:
- `delta_TE > 0` → k-mer enriquecido em TEs
- `delta_Ctrl > 0` → k-mer enriquecido no Controle

**Saídas:** planilha XLSX com 3 abas (top TE, top Ctrl, completo) + gráficos.

**Parâmetros ajustáveis em `main()`:**
```python
K_TAMANHOS = [15]
PASSO = 1
FREQ_MINIMA = 5   # descarta k-mers com menos de 5 ocorrências absolutas
TOP_N = 15
```

---

### `analisar_prevalencia_kmers.py`
Para os top k-mers selecionados, calcula:
- **n_seqs**: número de sequências distintas onde o k-mer ocorre
- **c_max**: contagem máxima em uma única sequência
- **γ** = c_max / c_total × 100%: percentual de concentração

K-mers com γ baixo e n_seqs alto são candidatos a assinaturas estruturais genuínas (≠ expansões locais em tandem).

---

### `teste_fisher_fdr.py`
Aplica o Teste Exato de Fisher bidirecional a cada k-mer e corrige os p-valores pelo método Benjamini-Hochberg (FDR). Define **candidatos fortes** como k-mers com:
- p-valor ajustado ≤ 0,05
- diversidade simbólica ≥ 3 (mínimo de 3 nucleotídeos distintos — filtra homopolímeros)

**Saídas:**
- `teste_fisher_resultados.csv`: todos os k-mers com p-valores
- `teste_fisher_candidatos_fortes.csv`: apenas os candidatos fortes

---

### `comparacao_manual_vs_deep.py`
Pipeline comparativa de ML. Treina em paralelo:

1. **Random Forest** com os top `TOP_KMERS` (padrão: 5.000) k-mers candidatos fortes como features
2. **CNN 1D** com as sequências brutas de DNA codificadas numericamente (autofeaturization)

**Correção de balanceamento por contagem de sequências aplicada aqui** (veja seção de Balanceamento acima).

**Parâmetros ajustáveis:**
```python
TOP_KMERS = 5_000    # número de k-mers para o Random Forest
MAX_LEN_DNA = 2_000  # comprimento fixo para a CNN (trunca/padding)
```

> **Memória:** cada 1.000 k-mers adicionais ≈ +80 MB de RAM.
> Aumente `TOP_KMERS` gradualmente se tiver memória disponível.

---

## 📈 Resultados Obtidos

### Pipeline de k-mers (Fisher)

| Métrica                          | Valor       |
|----------------------------------|-------------|
| K-mers únicos extraídos          | 620.481     |
| Significativos (p ajustado ≤ 5%) | 433.725     |
| Candidatos fortes (div. ≥ 3)     | 426.609     |
| Top motivo discriminativo        | `TGCTAGCAAGTCCCT` (cluster TIR-like) |
| Segundo motivo                   | `TTTTATGTGCCCCA` (possível LTR) |

### Classificação Supervisionada (após balanceamento 1:1)

| Métrica    | Random Forest | CNN 1D |
|------------|--------------|--------|
| Acurácia   | *em execução* | *pendente* |
| Precisão   | *em execução* | *pendente* |
| Recall     | *em execução* | *pendente* |
| F1-Score   | *em execução* | *pendente* |
| ROC-AUC    | *em execução* | *pendente* |

*(Atualizar após execução com balanceamento 1:1 corrigido)*

---

## Contexto Biológico

- **Organismo:** *Phakopsora pachyrhizi* (ferrugem asiática da soja)
- **Isolado:** K8108
- **Genoma:** ~1,25 Gb, ~93% TEs
- **Anotação de referência:** REPET/TEdenovo + LTRharvest (Marcelino-Guimarães et al., 2023)
- **TEs dominantes:** Retrotransposons LTR Gypsy (43% do genoma total) e transposons TIR

> **Nota:** Os dados de TE não constituem *ground truth* experimental — são anotações
> de outro pipeline preditivo. Esta pesquisa realiza uma **auditoria algorítmica**
> dessas predições, não um classificador novo.

---

## Referências Principais

- Gupta et al. / Marcelino-Guimarães et al. (2023). *Nature Communications*, 14, 1835.
- Benjamini & Hochberg (1995). *Journal of the Royal Statistical Society*, 57(1), 289–300.
- Breiman (2001). *Machine Learning*, 45(1), 5–32.
- Fisher (1935). *The Design of Experiments*.
- Pedregosa et al. (2011). *Journal of Machine Learning Research*, 12, 2825–2830.
- Yan et al. (2020). *Bioinformatics* — DeepTE.

---

## Problemas Conhecidos e Soluções

### `ArrayMemoryError: Unable to allocate X GiB`
Reduza `TOP_KMERS` em `comparacao_manual_vs_deep.py`:
```python
TOP_KMERS = 2_000  # valor menor usa menos memória
```

### Recall de TEs muito baixo (~31%) no Random Forest
Verifique se o balanceamento por contagem de sequências está ativo.
O script atual aplica undersampling automático — confirme que está usando
a versão mais recente de `comparacao_manual_vs_deep.py`.

### `UnicodeDecodeError` ao instalar requirements
Use o arquivo `requirements_ml_comparison_WINDOWS.txt` (sem emojis/acentos):
```bash
pip install -r requirements_ml_comparison_WINDOWS.txt
```

---

*Última atualização: julho de 2026*