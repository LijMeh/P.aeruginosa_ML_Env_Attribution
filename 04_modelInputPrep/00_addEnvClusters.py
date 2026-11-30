"""Add environment groupings to the genome metadata.

For each of six groupings (Env_Cluster_1 ... Env_Cluster_6) the Niche column is
mapped to a coarser or reduced set of environment classes; niches that a
grouping does not list receive NaN (they are dropped from that grouping).

Usage (from the repository root):
  python 04_modelInputPrep/00_addEnvClusters.py [input.csv] [output.csv]
Input:  CSV with a Niche column (default 00_data/Model_Input/testTrainMetadata.csv)
Output: the same table plus the columns Env_Cluster_1 ... Env_Cluster_6
        (default 00_data/Model_Input/envBlockedMetadata.csv)
Environment: ENV_ATTRIBUTION_DATA = directory that contains 00_data/
"""
import os
import pandas as pd
import sys
from pathlib import Path

DATA_ROOT = Path(os.environ.get("ENV_ATTRIBUTION_DATA", ".")) / "00_data"

# ---- Grouping definitions ----
# Each grouping maps a raw Niche label (left) to an environment class (right).
# Env_Cluster_1 keeps nearly every niche separate; Env_Cluster_2 and _3 merge
# related niches into broader classes (e.g. 'Other Clinical', 'Human Environment');
# Env_Cluster_4 to _6 list only a subset of niches, so all other niches become NaN
# and are excluded from that grouping. Labels such as 'early.CF' and
# 'Rectal/Feces' are the spellings used in the Niche column.
env_clusters = {
    'Env_Cluster_1': {
        'Lung': 'Other Lung',
        'Bronchiectasis': 'Bronchiectasis',
        'Pneumonia': 'Pneumonia',
        'CF': 'CF',
        'early.CF': 'Early CF',
        'Urinary': 'Urinary',
        'Wound': 'Wound',
        'Burn': 'Burn',
        'Blood': 'Blood',
        'Eye': 'Eye',
        'Terrestrial': 'Terrestrial',
        'Aquatic': 'Aquatic',
        'Human_Environment': 'Human Environment',
        'Animal': 'Animal',
        'Ocean': 'Ocean',
        'Built.Environment': 'Built Environment',
        'Hospital.Environment': 'Hospital Environment',
        'Rectal/Feces': 'Rectal-Feces',
        'Waste.Water': 'Waste Water',
    },
    'Env_Cluster_2': {
        'Lung': 'Other Lung',
        'Bronchiectasis': 'Bronchiectasis',
        'Pneumonia': 'Other Clinical',
        'CF': 'CF',
        'early.CF': 'Early CF',
        'Urinary': 'Urinary',
        'Wound': 'Wound',
        'Burn': 'Other Clinical',
        'Blood': 'Blood',
        'Eye': 'Other Clinical',
        'Terrestrial': 'Other Environmental',
        'Aquatic': 'Aquatic',
        'Human_Environment': 'Built Environment',
        'Animal': 'Animal',
        'Ocean': 'Other Environmental',
        'Built.Environment': 'Human Environment',
        'Hospital.Environment': 'Hospital Environment',
        'Rectal/Feces': 'Rectal-Feces',
        'Waste.Water': 'Human Environment',
    },
    'Env_Cluster_3': {
        'Lung': 'Other Lung',
        'Bronchiectasis': 'Bronchiectasis',
        'Pneumonia': 'Other Lung',
        'CF': 'CF',
        'early.CF': 'Early CF',
        'Urinary': 'Urinary',
        'Wound': 'Wound',
        'Burn': 'Other Clinical',
        'Blood': 'Blood',
        'Eye': 'Other Clinical',
        'Terrestrial': 'Other Environmental',
        'Aquatic': 'Aquatic',
        'Human_Environment': 'Built Environment',
        'Animal': 'Animal',
        'Ocean': 'Aquatic',
        'Built.Environment': 'Human Environment',
        'Hospital.Environment': 'Human Environment',
        'Rectal/Feces': 'Rectal-Feces',
        'Waste.Water': 'Human Environment',
    },
    'Env_Cluster_4': {
        'Lung': 'Other Lung',
        'Bronchiectasis': 'Bronchiectasis',
        'Pneumonia': 'Other Lung',
        'CF': 'CF',
        'early.CF': 'Early CF',
        'Urinary': 'Urinary',
        'Wound': 'Wound',
        'Blood': 'Blood',
        'Aquatic': 'Aquatic',
        'Ocean': 'Aquatic',
        'Hospital.Environment': 'Hospital Environment',
        'Rectal/Feces': 'Rectal-Feces',
    },
    'Env_Cluster_5': {
        'Bronchiectasis': 'Bronchiectasis',
        'Pneumonia': 'Pneumonia',
        'CF': 'CF',
        'early.CF': 'Early CF',
        'Urinary': 'Urinary',
        'Wound': 'Wound',
        'Blood': 'Blood',
        'Aquatic': 'Aquatic',
        'Ocean': 'Aquatic',
        'Hospital.Environment': 'Hospital Environment',
        'Rectal/Feces': 'Rectal-Feces',
    },
    'Env_Cluster_6': {
        'Bronchiectasis': 'Bronchiectasis',
        'CF': 'CF',
        'early.CF': 'Early CF',
        'Urinary': 'Urinary',
        'Wound': 'Wound',
        'Blood': 'Blood',
        'Aquatic': 'Aquatic',
        'Ocean': 'Aquatic',
        'Hospital.Environment': 'Hospital Environment',
        'Rectal/Feces': 'Rectal-Feces',
    },
}

# ---- Paths (command-line arguments override the defaults) ----
input_file = sys.argv[1] if len(sys.argv) > 1 else DATA_ROOT / "Model_Input" / "testTrainMetadata.csv"
output_file = sys.argv[2] if len(sys.argv) > 2 else DATA_ROOT / "Model_Input" / "envBlockedMetadata.csv"

# ---- Add one column per grouping ----
# Series.map returns NaN for any Niche value that is not a key of the mapping.
metadata = pd.read_csv(input_file)

for cluster_name, mapping in env_clusters.items():
    metadata[cluster_name] = metadata['Niche'].map(mapping)

# ---- Write output ----
metadata.to_csv(output_file, index=False)

print(f"Environment clusters added successfully")
print(f"Columns added: {', '.join(env_clusters.keys())}")
