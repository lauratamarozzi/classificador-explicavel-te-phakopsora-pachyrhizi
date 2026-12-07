"""Extração de atributos com background e k-mers persistidos.

Ajusta o modelo de Markov (F6) e os k-mers discriminativos (F7) no treino do K8108, salva
ambos e extrai as features. Usa os módulos background e layers do Geno-FE, que não fazem
parte deste repositório."""

import json
from pathlib import Path
from typing import List, Tuple

import pandas as pd
from tqdm import tqdm
from Bio.SeqRecord import SeqRecord

from background.background_markov_model import MarkovBackgroundModel
from background.background_kmer_identifier import get_discriminative_kmers

from layers.layer_1 import BaseCompositionExtractor
from layers.layer_2 import SubKmerFrequencyExtractor
from layers.layer_3 import ComplexityEntropyExtractor
from layers.layer_4 import RepeatStructureExtractor
from layers.layer_5 import ComplementarityExtractor
from layers.layer_6 import ObservedExpectedExtractor
from layers.layer_7 import DiscriminativeKmerExtractor

K_F2 = [2, 3]
K_F7 = 15
MARKOV_SAMPLE_RATIO = 0.80
F7_SAMPLE_RATIO = 0.10
RANDOM_SEED = 42

MARKOV_FILENAME = "markov_model.json"
KMERS_FILENAME = "target_kmers_f7.json"


def _montar_extratores(bg_model: MarkovBackgroundModel, target_kmers: List[str]):
    f1 = BaseCompositionExtractor()
    f2 = SubKmerFrequencyExtractor(k_list=K_F2)
    f3 = ComplexityEntropyExtractor(f1, f2)
    f4 = RepeatStructureExtractor()
    f5 = ComplementarityExtractor()
    f6 = ObservedExpectedExtractor(bg_model)
    f7 = DiscriminativeKmerExtractor(target_kmers=target_kmers, k=K_F7)
    return f1, f2, f3, f4, f5, f6, f7


def _extrair_uma_sequencia(record: SeqRecord, is_te: bool, extratores) -> dict:
    f1, f2, f3, f4, f5, f6, f7 = extratores
    seq = str(record.seq).upper().replace("N", "").strip()
    feats = {}
    feats.update(f1.extract(seq))
    f2_feats = f2.extract(seq)
    feats.update(f2_feats)
    feats.update(f3.extract(seq, precomputed_features=feats))
    feats.update(f4.extract(seq))
    feats.update(f5.extract(seq))
    feats.update(f6.extract(seq, precomputed_f2=f2_feats))
    feats.update(f7.extract(seq))
    feats["target"] = 1 if is_te else 0
    return feats


def ajustar_e_extrair_treino(
    tes_sequences: List[SeqRecord],
    ctrl_sequences: List[SeqRecord],
    pasta_modelos: Path,
) -> pd.DataFrame:
    pasta_modelos.mkdir(parents=True, exist_ok=True)

    print(">>> [Treino] Ajustando background de Markov (F6) no Controle K8108...")
    bg_model = MarkovBackgroundModel()
    markov_pct = max(1.0, MARKOV_SAMPLE_RATIO * 100)
    _, ctrl_leftover = bg_model.fit_from_sequences(ctrl_sequences, sample_percentage=markov_pct)
    bg_model.save(str(pasta_modelos / MARKOV_FILENAME))

    print(">>> [Treino] Ajustando k-mers discriminativos (F7)...")
    target_kmers, te_leftover, ctrl_leftover = get_discriminative_kmers(
        all_tes_sequences=tes_sequences,
        all_ctrl_sequences=ctrl_leftover,
        sample_ratio=F7_SAMPLE_RATIO,
        k=K_F7,
        random_seed=RANDOM_SEED,
    )
    with open(pasta_modelos / KMERS_FILENAME, "w") as f:
        json.dump(target_kmers, f, indent=2)

    print(f">>> Background (F6) e k-mers (F7) SALVOS em {pasta_modelos} - "
          f"serao reaplicados (sem recalcular) em qualquer dataset novo.")

    extratores = _montar_extratores(bg_model, target_kmers)

    linhas = []
    for record in tqdm(te_leftover, desc="Treino K8108 - TEs", unit="seq"):
        linhas.append(_extrair_uma_sequencia(record, True, extratores))
    for record in tqdm(ctrl_leftover, desc="Treino K8108 - Controle", unit="seq"):
        linhas.append(_extrair_uma_sequencia(record, False, extratores))

    return pd.DataFrame(linhas)


def aplicar_background_salvo(
    tes_sequences: List[SeqRecord],
    pasta_modelos: Path,
) -> pd.DataFrame:
    bg_model = MarkovBackgroundModel()
    bg_model.load(str(pasta_modelos / MARKOV_FILENAME))

    with open(pasta_modelos / KMERS_FILENAME) as f:
        target_kmers = json.load(f)

    extratores = _montar_extratores(bg_model, target_kmers)

    linhas = []
    for record in tqdm(tes_sequences, desc="Aplicando background salvo (sem controle)", unit="seq"):
        linhas.append(_extrair_uma_sequencia(record, True, extratores))

    return pd.DataFrame(linhas)
