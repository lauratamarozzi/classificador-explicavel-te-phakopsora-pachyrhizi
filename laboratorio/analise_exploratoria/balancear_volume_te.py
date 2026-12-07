"""Junção dos fragmentos de TE e subamostragem do controle.

Reúne os fragmentos das três regiões em um único arquivo de TEs e subamostra o controle
(seed 42) até o volume em pb dos TEs. Saída em dados_limpos/balanceado/.
O controle balanceado só é usado nas execuções exploratórias com k=20 e k=30;
o k=15 usa o controle completo."""

import os
import random
import logging
from Bio import SeqIO
import pandas as pd
from rich.logging import RichHandler

logging.basicConfig(level="INFO", format="%(message)s", handlers=[RichHandler(show_time=False)])
log = logging.getLogger("rich")

SEED = 42
random.seed(SEED)

RAZAO_CTRL_TE = 1.0


def contar_bp_total(arquivo_fasta):
    """Soma o total de pares de base e número de sequências de um FASTA."""
    total_bp = 0
    n_seqs = 0
    for record in SeqIO.parse(arquivo_fasta, "fasta"):
        total_bp += len(record.seq)
        n_seqs += 1
    return total_bp, n_seqs


def subamostrar_sequencias(arquivo_fasta, alvo_bp, nome_grupo):
    registros = list(SeqIO.parse(arquivo_fasta, "fasta"))
    random.shuffle(registros)

    selecionados = []
    acumulado = 0
    for rec in registros:
        if acumulado >= alvo_bp:
            break
        selecionados.append(rec)
        acumulado += len(rec.seq)

    pct_usado = 100 * len(selecionados) / len(registros) if registros else 0
    log.info(
        f"  {nome_grupo:<10} {len(selecionados):>6}/{len(registros):<6} sequências "
        f"({pct_usado:5.1f}%)  ->  {acumulado:>10,} pb  (alvo: {int(alvo_bp):,} pb)"
    )
    return selecionados, acumulado, pct_usado


def main():
    caminho_script = os.path.dirname(os.path.abspath(__file__))

    def encontrar_pasta_projeto(nome_pasta_alvo, inicio):
        atual = inicio
        for _ in range(6):
            candidato = os.path.join(atual, nome_pasta_alvo)
            if os.path.isdir(candidato):
                return candidato
            pai = os.path.dirname(atual)
            if pai == atual:
                break
            atual = pai
        return None

    pasta_dados = encontrar_pasta_projeto("dados_limpos", caminho_script)
    if pasta_dados is None:
        log.error("Pasta 'dados_limpos' não encontrada subindo a partir de "
                  f"{caminho_script}")
        log.error("   Verifique se o script está em algum lugar dentro do "
                  "projeto.")
        return

    pasta_raiz = os.path.dirname(pasta_dados)
    pasta_regioes  = os.path.join(pasta_dados, "regioes_tes")
    pasta_saida    = os.path.join(pasta_dados, "balanceado")
    os.makedirs(pasta_saida, exist_ok=True)

    arquivo_ctrl = os.path.join(pasta_dados, "K8108_genes_nao_TEs.fasta")
    regioes = {
        "cabeca": os.path.join(pasta_regioes, "K8108_TEs_cabeca.fasta"),
        "meio":   os.path.join(pasta_regioes, "K8108_TEs_meio.fasta"),
        "fim":    os.path.join(pasta_regioes, "K8108_TEs_fim.fasta"),
    }

    for nome, caminho in regioes.items():
        if not os.path.exists(caminho):
            log.error(f"Arquivo da região '{nome}' não encontrado: {caminho}")
            log.error("   Rode dividir_tes_regioes.py antes deste script.")
            return
    if not os.path.exists(arquivo_ctrl):
        log.error(f"Arquivo de Controle não encontrado: {arquivo_ctrl}")
        return

    log.info("Medindo volume total do TE (grupo de referência)...")
    bp_te_total = 0
    n_te_total  = 0
    fragmentos_te_todos = []
    for nome, caminho in regioes.items():
        bp, n = contar_bp_total(caminho)
        bp_te_total += bp
        n_te_total  += n
        log.info(f"   {nome:<8} {n:>5} sequências  |  {bp:>10,} pb")
        fragmentos_te_todos.extend(list(SeqIO.parse(caminho, "fasta")))

    log.info(f"   TOTAL TE: {n_te_total} fragmentos  |  {bp_te_total:,} pb\n")

    bp_ctrl_total, n_ctrl_total = contar_bp_total(arquivo_ctrl)
    log.info(f"Volume do Controle (antes do balanceamento): "
              f"{n_ctrl_total} sequências, {bp_ctrl_total:,} pb")
    log.info(f"   Razão bruta Ctrl/TE: {bp_ctrl_total / bp_te_total:.2f}x\n")

    alvo_ctrl_bp = bp_te_total * RAZAO_CTRL_TE
    log.info(f"Alvo de subamostragem do Controle: {int(alvo_ctrl_bp):,} pb "
              f"(= volume do TE × {RAZAO_CTRL_TE})\n")

    selecionados_ctrl, acumulado_ctrl, pct_ctrl = subamostrar_sequencias(
        arquivo_ctrl, alvo_ctrl_bp, "Controle"
    )

    arquivo_te_balanceado = os.path.join(pasta_saida, "K8108_TEs_balanceado.fasta")
    SeqIO.write(fragmentos_te_todos, arquivo_te_balanceado, "fasta")

    arquivo_ctrl_balanceado = os.path.join(pasta_saida, "K8108_Ctrl_balanceado.fasta")
    SeqIO.write(selecionados_ctrl, arquivo_ctrl_balanceado, "fasta")

    log.info(f"\nArquivos balanceados salvos em: {pasta_saida}")
    log.info(f"   TE balanceado:      {len(fragmentos_te_todos)} fragmentos, {bp_te_total:,} pb  "
              f"(100% usado — grupo de referência)")
    log.info(f"   Controle balanceado: {len(selecionados_ctrl)} sequências, {acumulado_ctrl:,} pb  "
              f"({pct_ctrl:.1f}% do Controle original)")
    log.info(f"   Razão final Ctrl/TE: {acumulado_ctrl / bp_te_total:.3f}  "
              f"(alvo era {RAZAO_CTRL_TE})")

    relatorio = [
        {
            "grupo": "TE",
            "pb_alvo": bp_te_total,
            "pb_obtido": bp_te_total,
            "n_sequencias_usadas": len(fragmentos_te_todos),
            "percentual_do_total_disponivel": 100.0,
        },
        {
            "grupo": "Controle",
            "pb_alvo": alvo_ctrl_bp,
            "pb_obtido": acumulado_ctrl,
            "n_sequencias_usadas": len(selecionados_ctrl),
            "percentual_do_total_disponivel": round(pct_ctrl, 2),
        },
    ]
    df_rel = pd.DataFrame(relatorio)
    caminho_relatorio = os.path.join(pasta_saida, "relatorio_balanceamento.csv")
    df_rel.to_csv(caminho_relatorio, index=False)
    log.info(f"   Relatório salvo em: {caminho_relatorio}")
    log.info(f"   Seed usada: {SEED}")
    log.info("\nPróximo passo: rodar subtracao_grafos_v3.py")


if __name__ == "__main__":
    main()
