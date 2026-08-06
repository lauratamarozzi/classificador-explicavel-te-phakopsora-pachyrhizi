```mermaid
flowchart TD
    %% Definição de Estilos
    classDef dados fill:#2d3436,stroke:#636e72,color:#fff,stroke-width:2px;
    classDef script fill:#0984e3,stroke:#74b9ff,color:#fff,stroke-width:2px;
    classDef saida fill:#00b894,stroke:#55efc4,color:#fff,stroke-width:2px;
    classDef graf fill:#e17055,stroke:#fab1a0,color:#fff,stroke-width:2px;

    %% ETAPA 1
    subgraph Pré-Processamento
        B1[(K8108_TEs_anotados.fa)]:::dados
        B2[(K8108_nao_TEs_genes.fna)]:::dados
        E1[ETAPA 1: Limpeza Manual]:::script
        
        B1 --> E1
        B2 --> E1
        
        L1[(TEs Limpos)]:::dados
        L2[(Controle Limpo)]:::dados
        E1 --> L1
        E1 --> L2
    end

    %% ETAPAS 2 e 3
    subgraph Balanceamento Estrutural
        E2[ETAPA 2: dividir_tes_regioes.py]:::script
        E3[ETAPA 3: balancear_volume_te.py]:::script
        
        L1 --> E2
        E2 -->|Regiões 5', meio, 3'| E3
        L2 -. Referência de Volume .-> E3
        
        BAL[(TEs Balanceados)]:::dados
        E3 --> BAL
    end

    %% ETAPA 4 e 5
    subgraph Grafos e Prevalência
        E4[ETAPA 4: subtracao_grafos_v3.py]:::script
        E5[ETAPA 5: analisar_prevalencia.py]:::script
        
        BAL --> E4
        L2 --> E4
        
        X1[features_v3_bidirecional.xlsx]:::saida
        C1[kmers_completo_k15.csv]:::saida
        E4 --> X1 & C1
        
        BAL --> E5
        X1 -->|Top K-mers| E5
        E5 --> TXT1[prevalencia_kmers.txt]:::saida
    end

    %% ETAPA 6
    subgraph Estatística
        E6[ETAPA 6: teste_fisher_fdr.py]:::script
        
        X1 --> E6
        BAL --> E6
        L2 --> E6
        
        C2[teste_fisher_candidatos_fortes.csv]:::saida
        E6 --> C2
    end

    %% ETAPA 7 e 8
    subgraph XAI e Machine Learning
        E7[ETAPA 7: AutoFE]:::script
        E8[ETAPA 8: comparacao_manual_vs_deep.py]:::script
        
        L1 --> E7
        L2 --> E7
        
        P1[(features_autofe.parquet)]:::dados
        E7 --> P1
        
        P1 --> E8
        
        M1((Modelo Random Forest)):::saida
        M2[feature_importance.csv]:::saida
        M3[Métricas e Gráficos ROC]:::graf
        
        E8 --> M1 & M2 & M3
    end
```