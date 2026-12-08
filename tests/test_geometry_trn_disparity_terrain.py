import sys
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
from geometry_trn_disparity_terrain import block_holdout_r2


def test_spatial_holdout_rewards_terrain_signal_not_position_alone():
    rng = np.random.default_rng(11)
    x = np.repeat(np.arange(4), 30).astype(float)
    terrain = rng.normal(size=120)
    target = 2.5 * terrain
    folds = x.astype(int)
    position_only = block_holdout_r2(x[:, None], target, folds)
    terrain_model = block_holdout_r2(np.column_stack((x, terrain)), target, folds)
    assert position_only < 0.1
    assert terrain_model > 0.99
