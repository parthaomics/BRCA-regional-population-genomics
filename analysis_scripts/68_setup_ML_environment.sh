#!/usr/bin/env bash
set -euo pipefail
cd /mnt/c/BRCA_October26
mkdir -p logs metadata/ML software
exec > >(tee logs/68_setup_ML_environment.log) 2>&1

# Prefer an existing stable Python interpreter; do not replace system Python.
PYTHON=python3
for candidate in python3.12 python3.13; do
    if command -v "$candidate" >/dev/null 2>&1; then
        PYTHON="$candidate"
        break
    fi
done
ENV_DIR=/mnt/c/BRCA_October26/software/ML_venv
echo "=== Selected interpreter ==="
"$PYTHON" --version
if [ ! -x "$ENV_DIR/bin/python" ]; then
    "$PYTHON" -m venv "$ENV_DIR"
fi
PY="$ENV_DIR/bin/python"
"$PY" -m pip install --upgrade pip

# Require precompiled wheels. Stop rather than attempt lengthy source builds.
# SHAP will be installed and checked separately when interpretation starts.
"$PY" -m pip install --only-binary=:all: \
    numpy scipy pandas scikit-learn xgboost matplotlib openpyxl

"$PY" - <<'PY'
import importlib
import json
import platform
import sys
from pathlib import Path
from importlib.metadata import version
import numpy as np
from sklearn.linear_model import LogisticRegression
from xgboost import XGBClassifier

packages = {
    'numpy': 'numpy', 'scipy': 'scipy', 'pandas': 'pandas',
    'scikit-learn': 'sklearn', 'xgboost': 'xgboost',
    'matplotlib': 'matplotlib', 'openpyxl': 'openpyxl',
}
versions = {}
for distribution, module in packages.items():
    importlib.import_module(module)
    versions[distribution] = version(distribution)
    print(f'{distribution}: {versions[distribution]}')

# Synthetic data only: check that both model implementations execute.
rng = np.random.default_rng(20261009)
X = rng.integers(0, 3, size=(100, 8)).astype(np.float32)
y = np.tile(np.arange(5), 20)
for name, model in [
    ('Logistic regression', LogisticRegression(max_iter=1000)),
    ('XGBoost', XGBClassifier(n_estimators=3, max_depth=2,
                             objective='multi:softprob', num_class=5,
                             n_jobs=2, random_state=20261009)),
]:
    model.fit(X, y)
    probabilities = model.predict_proba(X[:7])
    assert probabilities.shape == (7, 5)
    assert np.isfinite(probabilities).all()
    assert np.allclose(probabilities.sum(axis=1), 1, atol=1e-6)
    print(f'PASS: {name} synthetic execution check')

p = Path('/mnt/c/BRCA_October26/metadata/ML')
(p / 'ML_environment.json').write_text(json.dumps({
    'python': sys.version, 'executable': sys.executable,
    'platform': platform.platform(), 'packages': versions,
    'check_data': 'synthetic only; no project genotypes or labels read',
}, indent=2) + '\n')
print('ENVIRONMENT CHECKS PASSED.')
print('No project model trained and no held-out participants evaluated.')
PY

"$PY" -m pip freeze > metadata/ML/ML_requirements_locked.txt
"$PY" -m pip check
echo "Package versions saved in metadata/ML/ML_requirements_locked.txt"
echo "Use software/ML_venv/bin/python for subsequent ML scripts."
