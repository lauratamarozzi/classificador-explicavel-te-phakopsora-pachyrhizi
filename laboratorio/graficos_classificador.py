"""Gráficos de uma execução do classificador: acurácia balanceada, recall de TE e matrizes de confusão."""

from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import pandas as pd

from laboratorio.common import CLASSIFICADORES_DIR

NOME_EXPERIMENTO = {
    "intra_k8108":       "K8108\n(intra-espécie, fungo)",
    "intra_k8108_teste": "K8108 — Teste\n(intra-espécie)",
    "intra_k8108_validacao": "K8108 — Validação\n(intra-espécie)",
    "cross_soja":        "Soja\n(cross-espécie)",
    "cross_panteon":     "PanTEon-Fungo\n(cross-espécie)",
}

LABEL_CLASSE = {
    "pred_0": "Predito:\nNão-TE (controle)",
    "pred_1": "Predito:\nTE",
    "real_0": "Real:\nNão-TE (controle)",
    "real_1": "Real:\nTE",
}

TITULO_METRICA = {
    "balanced_accuracy": "Acurácia Balanceada",
    "recall_te":         "Recall da classe TE\n(sensibilidade para Elementos de Transposição)",
}


def _pasta_execucao(nome_modelo: str, run_id: str) -> Path:
    return CLASSIFICADORES_DIR / nome_modelo / run_id


def gerar_graficos(nome_modelo: str, run_id: str):
    run_dir = _pasta_execucao(nome_modelo, run_id)
    outdir = run_dir / "graficos"

    resumo_path = run_dir / "metricas_resumo_repeticoes.csv"
    if not resumo_path.exists():
        print(f"[aviso] {resumo_path} nao existe - nada para plotar.")
        return

    df = pd.read_csv(resumo_path)
    if "conjunto" in df.columns:
        df = df[df["conjunto"] == "teste"]
    df = df.set_index("experimento")

    outdir.mkdir(parents=True, exist_ok=True)

    _grafico_barras_metrica(df, outdir, "balanced_accuracy", nome_modelo)
    _grafico_barras_metrica(df, outdir, "recall_te", nome_modelo)
    _grafico_matrizes_confusao(nome_modelo, run_id, run_dir, outdir)

    print(f">>> Graficos de {nome_modelo} salvos em {outdir}")


def _grafico_barras_metrica(df: pd.DataFrame, outdir: Path, metrica: str, nome_modelo: str):
    col_media, col_desvio = f"{metrica}_mean", f"{metrica}_std"
    if col_media not in df.columns:
        return

    titulo = TITULO_METRICA.get(metrica, metrica)

    labels = [NOME_EXPERIMENTO.get(idx, idx) for idx in df.index]

    fig, ax = plt.subplots(figsize=(9, 5))
    x = range(len(df))
    bars = ax.bar(x, df[col_media], yerr=df[col_desvio], capsize=5,
                  color="#3b6ea5", alpha=0.85, edgecolor="#1a3f6f", linewidth=0.8)

    for bar, val in zip(bars, df[col_media]):
        if pd.notna(val):
            ax.text(bar.get_x() + bar.get_width() / 2,
                    val + 0.015, f"{val:.3f}",
                    ha="center", va="bottom", fontsize=9, color="#1a3f6f")

    ax.set_xticks(list(x))
    ax.set_xticklabels(labels, rotation=0, ha="center", fontsize=10)
    ax.set_ylim(0, 1.15)
    ax.set_ylabel(titulo, fontsize=11)
    ax.set_title(
        f"{nome_modelo.replace('_', ' ').title()} — {titulo}\n"
        f"(média ± desvio-padrão de 5 repetições, conjunto de teste)",
        fontsize=11
    )
    ax.grid(axis="y", linestyle="--", alpha=0.4)
    fig.tight_layout()
    fig.savefig(outdir / f"comparativo_{metrica}.png", dpi=150)
    plt.close(fig)


def _grafico_matrizes_confusao(nome_modelo: str, run_id: str, run_dir: Path, outdir: Path):
    pastas_rodada = sorted(d for d in run_dir.iterdir() if d.is_dir() and d.name.startswith("rodada_"))
    if not pastas_rodada:
        return

    acumulado = {}
    for pasta in pastas_rodada:
        for cm_path in sorted(pasta.glob("matriz_confusao_*.csv")):
            chave = cm_path.stem.replace("matriz_confusao_", "")
            cm = pd.read_csv(cm_path, index_col=0)
            acumulado[chave] = cm if chave not in acumulado else acumulado[chave] + cm

    for chave, cm in acumulado.items():

        cm_display = cm.copy()
        cm_display.columns = [LABEL_CLASSE.get(c, c) for c in cm.columns]
        cm_display.index   = [LABEL_CLASSE.get(r, r) for r in cm.index]

        nome_exp = NOME_EXPERIMENTO.get(chave, chave).replace("\n", " ")

        fig, ax = plt.subplots(figsize=(5, 4))
        im = ax.imshow(cm_display.values, cmap="Blues")
        ax.set_xticks(range(len(cm_display.columns)))
        ax.set_xticklabels(cm_display.columns, fontsize=9)
        ax.set_yticks(range(len(cm_display.index)))
        ax.set_yticklabels(cm_display.index, fontsize=9)

        vmax = cm_display.values.max() if cm_display.values.size else 1
        for i in range(cm_display.shape[0]):
            for j in range(cm_display.shape[1]):
                val = int(cm_display.values[i, j])
                ax.text(
                    j, i, f"{val:,}",
                    ha="center", va="center", fontsize=9,
                    color="white" if cm_display.values[i, j] > vmax / 2 else "black",
                )

        ax.set_xlabel("Classe predita pelo modelo", fontsize=9)
        ax.set_ylabel("Classe real (rótulo verdadeiro)", fontsize=9)
        ax.set_title(
            f"{nome_modelo.replace('_', ' ').title()}\n"
            f"{nome_exp}\n"
            f"(soma de {len(pastas_rodada)} rodadas)",
            fontsize=9
        )
        fig.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
        fig.tight_layout()
        fig.savefig(outdir / f"matriz_{chave}.png", dpi=150)
        plt.close(fig)
