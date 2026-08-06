# EMBASAMENTO CIENTÍFICO DOS SCRIPTS
## Projeto: Caracterização de TEs de *Phakopsora pachyrhizi*
### Autora: Laura Tamarozzi — IC/UEL, 2025–2026

---

## Introdução

Este documento registra a base científica e metodológica de cada decisão
técnica implementada nos scripts do projeto. Para cada script, são indicados:
(i) a escolha técnica, (ii) o fundamento teórico ou empírico que a justifica,
e (iii) a referência bibliográfica correspondente.

---

## 1. `dividir_tes_regioes.py` — Divisão estrutural das sequências

### Divisão em terços proporcionais (5′ / central / 3′)
**Fundamento:** Transposons de Classe I (retrotransposons LTR como Gypsy e
Copia) possuem estrutura tripartite com regiões terminais altamente conservadas
(LTRs) flanqueando um corpo interno que contém genes funcionais (gag, pol,
integrase, RNase H). Transposons de Classe II (DNA transposons) possuem TIRs
nas extremidades, reconhecidas pela transposase. A divisão em terços permite
investigar se assinaturas de k-mers se concentram nas extremidades
(onde LTRs/TIRs estão localizados) ou no corpo central.

**Referências:**
- Wicker, T. et al. (2007). A unified classification system for eukaryotic
  transposable elements. *Nature Reviews Genetics*, 8(12), 973–982.
  https://doi.org/10.1038/nrg2165
- Scalliet (Gupta, Marcelino-Guimarães et al.) (2023). Major proliferation of
  transposable elements shaped the genome of the soybean rust pathogen
  *Phakopsora pachyrhizi*. *Nature Communications*, 14, 1835.
  https://doi.org/10.1038/s41467-023-37551-4

### Descarte de sequências < 300 pb
**Fundamento:** Com k=15, o número de k-mers por terço seria inferior a
`(300/3 - 15 + 1) = 86`, insuficiente para estimativas estáveis de frequência
relativa. O limiar de 300 pb garante ao menos 85 k-mers por região.

---

## 2. `balancear_volume_te.py` — Balanceamento por volume de nucleotídeos

### Equalização por pares de base (pb), não por número de sequências
**Fundamento:** TEs compõem ~93% do genoma de *P. pachyrhizi*, resultando em
volume de DNA ordens de grandeza maior que o controle. A comparação direta
de contagens absolutas de k-mers entre os grupos enviesa qualquer k-mer para
o lado de maior volume, independentemente de enriquecimento biológico real.
Esta estratégia é análoga à normalização por CPM (*Counts Per Million*) em
RNA-seq, que divide o volume de contagens pelo tamanho da biblioteca.

**Referências:**
- Robinson, M.D. & Oshlack, A. (2010). A scaling normalization method for
  differential expression analysis of RNA-seq data. *Genome Biology*, 11, R25.
  https://doi.org/10.1186/gb-2010-11-3-r25
- Dillies, M.A. et al. (2013). A comprehensive evaluation of normalization
  methods for Illumina high-throughput RNA sequencing data analysis.
  *Briefings in Bioinformatics*, 14(6), 671–683.
  https://doi.org/10.1093/bib/bbs046

### Semente aleatória fixa (seed=42)
**Fundamento:** Reprodutibilidade computacional. A semente fixa garante que
qualquer pessoa que execute o script obtenha exatamente o mesmo subconjunto
de sequências, requisito padrão em pesquisa computacional reprodutível.

**Referência:**
- Wilson, G. et al. (2017). Good enough practices in scientific computing.
  *PLOS Computational Biology*, 13(6), e1005510.
  https://doi.org/10.1371/journal.pcbi.1005510

---

## 3. `subtracao_grafos_v3.py` — Extração de k-mers e subtração bidirecional

### Conceito de K-mer
**Fundamento:** K-mers são subsequências contíguas de comprimento fixo k
extraídas de sequências biológicas por janela deslizante. Constituem uma
representação vetorial compacta da composição nucleotídica, livres de
alinhamento, amplamente usadas em bioinformática.

**Referências:**
- Compeau, P. & Pevzner, P. (2015). *Bioinformatics Algorithms: An Active
  Learning Approach*. Active Learning Publishers.
- Zielezinski, A. et al. (2017). Alignment-free sequence comparison: benefits,
  applications, and tools. *Genome Biology*, 18, 186.
  https://doi.org/10.1186/s13059-017-1319-7

### Escolha de k=15
**Fundamento:** k=15 representa um compromisso entre:
- **Especificidade**: com k=15, o espaço teórico é 4^15 ≈ 1 bilhão de k-mers
  distintos, tornando coincidências aleatórias raras;
- **Cobertura**: k-mers de 15 bp cobrem regiões biológicas relevantes como
  motivos conservados de LTRs e TIRs (~15-20 bp de comprimento);
- **Custo computacional**: k > 20 aumenta exponencialmente o espaço sem ganho
  proporcional de informação no tamanho do dataset disponível.

**Referências:**
- Zielezinski et al. (2017) — mesma referência acima
- Melo, A.O.M. (2014). *Classificação de sequências biológicas utilizando
  grafos de transição de k-mers*. Dissertação, UEL.

### Passo unitário (step=1) em vez de passo=3 (códon)
**Fundamento:** TEs frequentemente localizam-se em regiões não-codificantes
ou possuem mutações que corrompem o *reading frame*. Usar passo=3
(equivalente a percorrer por códons) perderia a maioria dos k-mers em regiões
de TEs. O passo unitário captura todos os padrões posicionais sem assumir
estrutura de tradução.

### Subtração bidirecional (delta_TE e delta_Ctrl)
**Fundamento:** Versões anteriores exportavam apenas k-mers com delta_TE > 0
(enriquecidos em TE), perdendo metade da informação. A subtração bidirecional
caracteriza simultaneamente as assinaturas de TE e de Controle, permitindo
delimitar a fronteira entre as classes e identificar k-mers
diagnósticos para ambas.

### Filtro de suporte mínimo (freq_minima=5)
**Fundamento:** K-mers observados menos de 5 vezes em todo o dataset são
estatisticamente instáveis — sua frequência relativa tem alta variância
amostral. O filtro elimina ruído sem custo biológico significativo, pois
assinaturas estruturais reais de TEs são, por definição, recorrentes.

### Frequência relativa em vez de contagem absoluta
**Fundamento:** Idem ao balanceamento por pb — normalização pela soma total
de k-mers em cada classe elimina o viés de volume residual.

---

## 4. `analisar_prevalencia_kmers.py` — Análise de prevalência

### Métricas: n_seqs, c_max e γ (percentual de concentração)
**Fundamento:** Uma diferença de frequência relativa alta (delta_TE elevado)
pode resultar de dois cenários biologicamente distintos:
1. **Assinatura recorrente**: k-mer presente em muitas sequências independentes
   → indica motivo estrutural da família de TE
2. **Expansão local**: k-mer ocorre repetidamente em tandem em poucas
   sequências → indica microssatélite específico de uma cópia, sem
   generalização para a família

A métrica γ = c_max/c_total distingue esses cenários: valores baixos indicam
distribuição ampla (cenário 1), valores altos indicam concentração (cenário 2).
Esta abordagem é análoga à análise de *copy number* de TEs.

**Referências:**
- Bourque, G. et al. (2018). Ten things you should know about transposable
  elements. *Genome Biology*, 19, 199.
  https://doi.org/10.1186/s13059-018-1577-z
- Loehrer, M. et al. (2014). *Phakopsora pachyrhizi*: of plant immune
  suppression and targeted genomics. *Molecular Plant Pathology*, 15, 323–330.

---

## 5. `teste_fisher_fdr.py` — Seleção estatística de atributos

### Teste Exato de Fisher
**Fundamento:** O Teste Exato de Fisher avalia, para cada k-mer, se a
diferença de proporção entre TE e Controle é estatisticamente improvável
de ocorrer por acaso. É preferível ao qui-quadrado para tabelas de
contingência 2×2, especialmente quando alguma célula tem frequência esperada
baixa. Sendo bidirecional (*two-sided*), detecta tanto enriquecimento em TE
quanto em Controle.

**Referência:**
- Fisher, R.A. (1935). *The Design of Experiments*. Oliver & Boyd, Edinburgh.

### Correção de Bonferroni (considerada e descartada)
**Fundamento da exclusão:** Com m=620.481 testes, Bonferroni exigiria
α_corrigido ≈ 8×10⁻⁸, um limiar ultrarrestritivo que descartaria k-mers
com enriquecimento biológico real. Em estudos genômicos de larga escala,
Bonferroni é reconhecido como excessivamente conservador por controlar o
FWER (*Family-Wise Error Rate*) — a probabilidade de *qualquer* falso positivo.

**Referências:**
- Bonferroni, C.E. (1936). Teoria statistica delle classi e calcolo delle
  probabilità. *Pubbl. del R. Ist. Sup. di Scienze Econ. e Comm. di Firenze*.
- Dunn, O.J. (1961). Multiple comparisons among means.
  *Journal of the American Statistical Association*, 56(293), 52–64.

### FDR Benjamini-Hochberg (escolhido)
**Fundamento:** O FDR controla a proporção esperada de falsos positivos entre
os resultados declarados significativos (≤5%), em vez de exigir que nenhum
exista. É o método padrão em estudos genômicos, proteômicos e de
expressão diferencial. Com 620.481 testes e α=0,05, o FDR mantém o poder
estatístico necessário para descoberta enquanto controla a taxa de descobertas
falsas.

**Referência:**
- Benjamini, Y. & Hochberg, Y. (1995). Controlling the false discovery rate:
  a practical and powerful approach to multiple testing.
  *Journal of the Royal Statistical Society B*, 57(1), 289–300.

### Filtro de diversidade simbólica (≥3 nucleotídeos distintos)
**Fundamento:** K-mers de baixa complexidade (poly-A, repetições AT/GC)
apresentam p-valores extremamente significativos em TEs ricos em retrotransposons
— que possuem caudas poli-A características (LINEs) e resíduos de inserção —
mas não representam assinaturas estruturais específicas. O filtro foi
desenvolvido especificamente neste projeto como camada biológica complementar
ao critério puramente estatístico.

**Referências:**
- Bourque et al. (2018) — mesma referência acima
- Scalliet (Gupta, Marcelino-Guimarães et al.) (2023) — mesma referência acima

### Implementação local de Benjamini-Hochberg (sem statsmodels)
**Fundamento:** O pacote statsmodels apresentou conflitos de dependência no
ambiente Windows. A implementação local replica exatamente o algoritmo
publicado em Benjamini & Hochberg (1995), validada para produzir resultados
idênticos aos da função `multipletests` do statsmodels.

---

## 6. `comparacao_manual_vs_deep.py` — Classificação supervisionada

### Paradigma de feature engineering manual com Random Forest

#### Representação por frequência relativa de k-mers
**Fundamento:** Cada sequência é representada como vetor de frequências
relativas dos k-mers candidatos fortes. A normalização por sequência (dividir
pelo total de k-mers na sequência) garante que sequências de comprimentos
diferentes contribuam comparativamente.

#### Random Forest
**Fundamento:** Random Forest é um método *ensemble* que combina múltiplas
Árvores de Decisão treinadas em *bootstrap samples*, usando seleção aleatória
de features em cada divisão (*feature randomization*). Apresenta:
- Alta robustez a ruído e overfitting;
- Cálculo natural de importância de atributos (*feature importance*);
- Capacidade de lidar com dados de alta dimensionalidade;
- Sem suposições sobre distribuição dos dados.
É especialmente adequado ao objetivo de interpretabilidade (XAI), pois
a importância de features traduz diretamente "quais k-mers o modelo usa
para distinguir TE de Controle".

**Referências:**
- Breiman, L. (2001). Random forests. *Machine Learning*, 45(1), 5–32.
  https://doi.org/10.1023/A:1010933404324
- Breiman, L., Friedman, J.H., Olshen, R.A. & Stone, C.J. (1984).
  *Classification and Regression Trees*. Wadsworth.
- Pedregosa, F. et al. (2011). Scikit-learn: Machine learning in Python.
  *Journal of Machine Learning Research*, 12, 2825–2830.

#### Índice de Gini como critério de divisão
**Fundamento:** O índice de Gini mede a impureza de cada nó da árvore.
É equivalente à entropia de informação para dados binários e computacionalmente
mais eficiente para datasets de alta dimensionalidade.

#### Configuração: 100 árvores, profundidade máxima 15
**Fundamento:** 100 árvores é o valor mínimo reconhecido na literatura para
estabilização da estimativa de importância de features. Profundidade 15 evita
overfitting sem perda significativa de poder discriminativo para dados com
~5-15k amostras.

#### Divisão treino/teste 80/20 com estratificação
**Fundamento:** Proporção padrão em ML para datasets de tamanho moderado.
A estratificação garante que ambos os conjuntos mantenham a mesma proporção
de classes, preservando representatividade.

### Balanceamento por contagem de sequências (undersampling 1:1)
**Fundamento:** Vide Seção 2 — o balanceamento por pb (script anterior) não
garante igualdade de exemplos de treinamento. Com razão 1:2,6 (TE:Ctrl),
o modelo aprende a prever "Controle" por padrão. O undersampling elimina
esse viés sem introduzir dados sintéticos, preservando a distribuição natural
das classes.

**Referências:**
- He, H. & Garcia, E.A. (2009). Learning from imbalanced data.
  *IEEE Transactions on Knowledge and Data Engineering*, 21(9), 1263–1284.
- Pedregosa et al. (2011) — mesma referência acima

### Matriz esparsa (scipy.sparse) para a feature matrix
**Fundamento:** Com 21.159 sequências e até 426.609 k-mers candidatos,
uma matriz densa float64 ocuparia ~67 GB de RAM. Como a maioria das sequências
não contém a maioria dos k-mers (matriz >99% zeros), a representação esparsa
armazena apenas os valores não-nulos, reduzindo o uso de memória para ~100 MB.
O RandomForestClassifier do scikit-learn aceita matrizes esparsas nativamente.

**Referência:**
- Harris, C.R. et al. (2020). Array programming with NumPy. *Nature*, 585,
  357–362. https://doi.org/10.1038/s41586-020-2649-2

### Seleção dos top N k-mers por delta_TE
**Fundamento:** Para viabilidade computacional, os k-mers são ranqueados por
delta_TE (enriquecimento empírico em TEs) e apenas os N mais discriminativos
são usados como features. Essa seleção prévia constitui um passo de feature
selection baseado em critério de relevância univariada, amplamente utilizado
como etapa de pré-processamento antes de modelos de alta dimensionalidade.

---

## 7. `run_manager.py` — Gerenciamento de runs

### Versionamento por timestamp (YYYYMMDD_HHMMSS)
**Fundamento:** Cada execução científica pode produzir resultados diferentes
dependendo dos parâmetros escolhidos, versão dos dados ou ajustes metodológicos.
O versionamento por timestamp garante rastreabilidade e reprodutibilidade,
permitindo comparar resultados de múltiplas execuções sem perda de informação.
Esta prática é alinhada com os princípios de ciência computacional reprodutível.

**Referência:**
- Wilson et al. (2017) — mesma referência da seção 2

### run_metadata.json
**Fundamento:** Documenta automaticamente os parâmetros de cada execução
(k, freq_mínima, TOP_KMERS, etc.), garantindo que os resultados possam ser
interpretados e reproduzidos mesmo meses após a geração.

---

## Referências Consolidadas

| Chave | Referência |
|---|---|
| Wicker2007 | Wicker et al. (2007). *Nat Rev Genet*, 8, 973–982 |
| Scalliet2023 | Gupta, Marcelino-Guimarães et al. (2023). *Nat Commun*, 14, 1835 |
| Compeau2015 | Compeau & Pevzner (2015). *Bioinformatics Algorithms* |
| Zielezinski2017 | Zielezinski et al. (2017). *Genome Biol*, 18, 186 |
| Melo2014 | Melo (2014). Dissertação, UEL |
| Robinson2010 | Robinson & Oshlack (2010). *Genome Biol*, 11, R25 |
| Bourque2018 | Bourque et al. (2018). *Genome Biol*, 19, 199 |
| Fisher1935 | Fisher (1935). *The Design of Experiments* |
| Bonferroni1936 | Bonferroni (1936). *Pubbl. R. Ist. Sup. Firenze* |
| Dunn1961 | Dunn (1961). *JASA*, 56, 52–64 |
| BenjaminiHochberg1995 | Benjamini & Hochberg (1995). *JRSS-B*, 57, 289–300 |
| Breiman2001 | Breiman (2001). *Machine Learning*, 45, 5–32 |
| Breiman1984 | Breiman et al. (1984). *Classification and Regression Trees* |
| Pedregosa2011 | Pedregosa et al. (2011). *JMLR*, 12, 2825–2830 |
| Harris2020 | Harris et al. (2020). *Nature*, 585, 357–362 |
| He2009 | He & Garcia (2009). *IEEE TKDE*, 21, 1263–1284 |
| Wilson2017 | Wilson et al. (2017). *PLOS Comput Biol*, 13, e1005510 |

---

*Documento gerado em julho de 2026 — Laura Tamarozzi / IC-UEL*
