"""Utilidades dos classificadores.

Divisão estratificada 70/15/15, métricas e gravação dos resultados. Lê as features geradas
pelo Geno-FE em outputs/features/ e grava em outputs/classificadores/."""

from datetime import datetime
from pathlib import Path

import numpy as np
import pandas as pd
from sklearn.metrics import (
    balanced_accuracy_score,
    confusion_matrix,
    f1_score,
    precision_score,
    recall_score,
    roc_auc_score,
)
from sklearn.model_selection import train_test_split

BASE_DIR = Path(__file__).resolve().parent.parent
OUTPUTS = BASE_DIR / "outputs"
FEATURES_DIR = OUTPUTS / "features"
CLASSIFICADORES_DIR = OUTPUTS / "classificadores"

SEED = 42
N_REPETICOES = 5


def novo_run_id() -> str:
    return datetime.now().strftime("%Y%m%d_%H%M%S")


def ultima_rodada_features() -> Path:
    if not FEATURES_DIR.exists():
        raise FileNotFoundError(
            f"Nao encontrei {FEATURES_DIR}. Rode primeiro core/run_pipeline.py."
        )
    rodadas = sorted(d for d in FEATURES_DIR.iterdir() if d.is_dir())
    if not rodadas:
        raise FileNotFoundError(
            f"Nenhuma rodada de features em {FEATURES_DIR}. "
            "Rode primeiro core/run_pipeline.py."
        )
    return rodadas[-1]


def carregar_features(nome_arquivo: str, rodada_dir: Path) -> pd.DataFrame:
    path = rodada_dir / nome_arquivo
    if not path.exists():
        raise FileNotFoundError(f"Nao encontrei {path}.")
    return pd.read_csv(path)


def split_treino_teste_validacao(df: pd.DataFrame, seed: int):
    y = df["target"]
    X = df.drop(columns=["target"])

    idx = np.arange(len(df))
    idx_tr, idx_resto = train_test_split(
        idx, test_size=0.30, random_state=seed, stratify=y
    )
    idx_val, idx_te = train_test_split(
        idx_resto, test_size=0.50, random_state=seed, stratify=y.iloc[idx_resto]
    )

    return (
        X.iloc[idx_tr], X.iloc[idx_val], X.iloc[idx_te],
        y.iloc[idx_tr], y.iloc[idx_val], y.iloc[idx_te],
        idx_tr, idx_val, idx_te,
    )


def avaliar(nome_experimento: str, y_true, y_pred, y_proba=None) -> dict:
    row = {"experimento": nome_experimento, "n": len(y_true)}
    classes_presentes = set(y_true)

    if len(classes_presentes) < 2:
        row["balanced_accuracy"] = float("nan")
        row["precision_te"] = float("nan")
        row["recall_te"] = recall_score(y_true, y_pred, zero_division=0)
        row["f1_te"] = float("nan")
        row["roc_auc"] = float("nan")
        row["obs"] = "sem classe negativa (background reaplicado) - so recall_te e valido"
        print(
            f"    {nome_experimento:<30s} [sem negativo] recall_TE={row['recall_te']:.4f}"
        )
        return row

    row["balanced_accuracy"] = balanced_accuracy_score(y_true, y_pred)
    row["precision_te"] = precision_score(y_true, y_pred, zero_division=0)
    row["recall_te"] = recall_score(y_true, y_pred, zero_division=0)
    row["f1_te"] = f1_score(y_true, y_pred, zero_division=0)
    if y_proba is not None:
        try:
            row["roc_auc"] = roc_auc_score(y_true, y_proba)
        except ValueError:
            row["roc_auc"] = float("nan")
    print(
        f"    {nome_experimento:<30s} bal_acc={row['balanced_accuracy']:.4f}  "
        f"recall_TE={row['recall_te']:.4f}  f1_TE={row['f1_te']:.4f}"
    )
    return row


def pasta_rodada_classificador(nome_modelo: str, run_id: str, subpasta: str = None) -> Path:
    base = CLASSIFICADORES_DIR / nome_modelo / run_id
    if subpasta:
        base = base / subpasta
    base.mkdir(parents=True, exist_ok=True)
    return base


def salvar_matriz_confusao(nome_modelo, run_id, nome_experimento, y_true, y_pred, subpasta=None) -> pd.DataFrame:
    outdir = pasta_rodada_classificador(nome_modelo, run_id, subpasta)
    labels = sorted(set(y_true) | set(y_pred))
    cm = confusion_matrix(y_true, y_pred, labels=labels)
    df_cm = pd.DataFrame(
        cm,
        index=[f"real_{l}" for l in labels],
        columns=[f"pred_{l}" for l in labels],
    )
    df_cm.to_csv(outdir / f"matriz_confusao_{nome_experimento}.csv")
    return df_cm


def salvar_importancias(nome_modelo, run_id, nome_experimento, colunas, importancias, subpasta=None) -> pd.Series:
    outdir = pasta_rodada_classificador(nome_modelo, run_id, subpasta)
    s = pd.Series(importancias, index=colunas, name="importancia").sort_values(ascending=False)
    s.to_csv(outdir / f"importancias_{nome_experimento}.csv")
    return s


def salvar_shap_summary(nome_modelo, run_id, nome_experimento, clf, X_sample, subpasta=None, seed=SEED, max_amostras=500):
    try:
        import shap
    except ImportError:
        print("    [aviso] pacote 'shap' nao instalado - pulando SHAP (pip install shap).")
        return None

    outdir = pasta_rodada_classificador(nome_modelo, run_id, subpasta)
    amostra = X_sample.sample(n=min(max_amostras, len(X_sample)), random_state=seed)

    try:
        explainer = shap.TreeExplainer(clf)
        shap_values = explainer.shap_values(amostra)
        if isinstance(shap_values, list):
            shap_values = shap_values[-1]
        mean_abs_shap = np.abs(shap_values).mean(axis=0)
        s = pd.Series(mean_abs_shap, index=amostra.columns, name="mean_abs_shap").sort_values(ascending=False)
        s.to_csv(outdir / f"shap_summary_{nome_experimento}.csv")
        return s
    except Exception as exc:
        print(f"    [aviso] SHAP falhou para '{nome_experimento}': {exc}")
        return None


def salvar_metricas(nome_modelo, run_id, rows, subpasta=None) -> pd.DataFrame:
    outdir = pasta_rodada_classificador(nome_modelo, run_id, subpasta)
    df = pd.DataFrame(rows)
    df.to_csv(outdir / "metricas.csv", index=False)
    return df


def resumir_repeticoes(nome_modelo, run_id, todas_as_linhas) -> pd.DataFrame:
    df = pd.DataFrame(todas_as_linhas)
    outdir = pasta_rodada_classificador(nome_modelo, run_id)
    df.to_csv(outdir / "metricas_todas_rodadas.csv", index=False)

    chave_grupo = ["experimento", "conjunto"] if "conjunto" in df.columns else ["experimento"]
    colunas_metricas = [
        c for c in df.columns
        if c not in (*chave_grupo, "rodada", "n") and pd.api.types.is_numeric_dtype(df[c])
    ]

    resumo = df.groupby(chave_grupo)[colunas_metricas].agg(["mean", "std"])
    resumo.columns = [f"{metrica}_{estat}" for metrica, estat in resumo.columns]
    resumo = resumo.reset_index()
    resumo.to_csv(outdir / "metricas_resumo_repeticoes.csv", index=False)

    historico_path = CLASSIFICADORES_DIR / nome_modelo / "historico_metricas.csv"
    historico_path.parent.mkdir(parents=True, exist_ok=True)
    df_hist = df.copy()
    df_hist["run_id"] = run_id
    if historico_path.exists():
        df_hist = pd.concat([pd.read_csv(historico_path), df_hist], ignore_index=True)
    df_hist.to_csv(historico_path, index=False)

    print(
        f"\n>>> Resumo (media +- desvio de {N_REPETICOES} rodadas) em "
        f"{outdir / 'metricas_resumo_repeticoes.csv'}"
    )
    return resumo
