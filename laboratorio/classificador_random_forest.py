"""Random Forest (300 árvores, class_weight balanced) sobre as features do K8108.

Divisão 70/15/15 estratificada e 5 repetições (seeds 42 a 46).
Uso, a partir da raiz: python laboratorio/classificador_random_forest.py [pasta_de_features]"""

import sys
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent.parent
sys.path.append(str(BASE_DIR))

from sklearn.ensemble import RandomForestClassifier

from laboratorio.common import (
    SEED, N_REPETICOES,
    carregar_features, ultima_rodada_features, split_treino_teste_validacao,
    avaliar, salvar_matriz_confusao, salvar_importancias, salvar_shap_summary,
    salvar_metricas, resumir_repeticoes, novo_run_id,
)
from laboratorio.graficos_classificador import gerar_graficos

NOME_MODELO = "random_forest"

DATASETS_CROSS_ESPECIE = ["soja", "panteon"]


def treinar_rf(X_train, y_train, seed: int) -> RandomForestClassifier:
    clf = RandomForestClassifier(
        n_estimators=300, random_state=seed, n_jobs=-1, class_weight="balanced"
    )
    clf.fit(X_train, y_train)
    return clf


def rodar_uma_repeticao(rodada_dir: Path, run_id: str, rodada: int, seed: int) -> list[dict]:
    subpasta = f"rodada_{rodada}"
    rows = []

    print(f"\n### RODADA {rodada}/{N_REPETICOES} (seed={seed}) ###")

    df_k8108 = carregar_features("features_k8108.csv", rodada_dir)
    X_tr, X_val, X_te, y_tr, y_val, y_te, *_ = split_treino_teste_validacao(df_k8108, seed)
    clf = treinar_rf(X_tr, y_tr, seed)

    for conjunto, X_c, y_c in [("validacao", X_val, y_val), ("teste", X_te, y_te)]:
        pred = clf.predict(X_c)
        proba = clf.predict_proba(X_c)[:, 1]
        r = avaliar(f"intra_k8108 ({conjunto})", y_c, pred, proba)
        r.update(experimento="intra_k8108", conjunto=conjunto, rodada=rodada)
        rows.append(r)
        salvar_matriz_confusao(NOME_MODELO, run_id, f"intra_k8108_{conjunto}", y_c, pred, subpasta)

    salvar_importancias(NOME_MODELO, run_id, "intra_k8108", X_tr.columns, clf.feature_importances_, subpasta)
    salvar_shap_summary(NOME_MODELO, run_id, "intra_k8108", clf, X_te, subpasta, seed)

    for dataset_nome in DATASETS_CROSS_ESPECIE:
        caminho = rodada_dir / f"features_{dataset_nome}.csv"
        if not caminho.exists():
            continue
        df_cross = carregar_features(f"features_{dataset_nome}.csv", rodada_dir)
        X_cross = df_cross.drop(columns=["target"])
        y_cross = df_cross["target"]

        pred = clf.predict(X_cross)
        proba = clf.predict_proba(X_cross)[:, 1]
        r = avaliar(f"cross_{dataset_nome}", y_cross, pred, proba)
        r.update(experimento=f"cross_{dataset_nome}", conjunto="teste", rodada=rodada)
        rows.append(r)
        salvar_matriz_confusao(NOME_MODELO, run_id, f"cross_{dataset_nome}", y_cross, pred, subpasta)

    salvar_metricas(NOME_MODELO, run_id, rows, subpasta)
    return rows


def run(rodada_features: str = None):
    rodada_dir = Path(rodada_features) if rodada_features else ultima_rodada_features()
    print(f">>> {NOME_MODELO}: usando features da rodada {rodada_dir}")

    run_id = novo_run_id()
    todas_as_linhas = []
    for i in range(N_REPETICOES):
        rodada = i + 1
        seed = SEED + i
        todas_as_linhas.extend(rodar_uma_repeticao(rodada_dir, run_id, rodada, seed))

    resumir_repeticoes(NOME_MODELO, run_id, todas_as_linhas)
    gerar_graficos(NOME_MODELO, run_id)


if __name__ == "__main__":
    run(sys.argv[1] if len(sys.argv) > 1 else None)
