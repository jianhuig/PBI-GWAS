#!/usr/bin/env python3
import numpy as np
import pandas as pd
from tabpfn import TabPFNRegressor

PREDICTORS = [
    "age", "sex", "creatinine", "bmi", "urea", "albumin", "glucose", "hba1c",
    "diabetes", "sbp", "dbp", "hypertension", "hdl", "ldl", "triglycerides",
    "cvd", "smoking",
]
CATEGORICAL_PREDICTORS = {"sex", "diabetes", "hypertension", "cvd", "smoking"}
SEED = 1997
N_ESTIMATORS = 8
BATCH_SIZE = 20_000


def main():
    train = pd.read_csv("train.csv", dtype={"f.eid": str})
    ablation = pd.read_csv("ablation.csv", dtype={"f.eid": str})
    holdout = pd.read_csv("holdout.csv", dtype={"f.eid": str})
    evaluation = pd.concat([ablation, holdout], ignore_index=True)

    categorical = [i for i, name in enumerate(PREDICTORS) if name in CATEGORICAL_PREDICTORS]
    model = TabPFNRegressor(
        random_state=SEED, n_estimators=N_ESTIMATORS, fit_mode="fit_with_cache",
        keep_cache_on_device=False, categorical_features_indices=categorical,
    )
    model.fit(train[PREDICTORS], train["y"])

    features = evaluation[PREDICTORS]
    yhat = np.concatenate([
        model.predict(features.iloc[start:start + BATCH_SIZE])
        for start in range(0, len(features), BATCH_SIZE)
    ])
    pd.DataFrame({"f.eid": evaluation["f.eid"], "yhat": yhat}).to_csv("predictions.csv", index=False)


if __name__ == "__main__":
    main()
