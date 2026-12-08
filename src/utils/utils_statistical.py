import numpy as np
import pandas as pd
import statsmodels.api as sm
from statsmodels.stats.outliers_influence import variance_inflation_factor
from scipy.stats import f as linregress


class RegressionUtils:

    @staticmethod
    def fit_model(y, X):
        n = len(y)
        Xc = sm.add_constant(X)
        model = sm.OLS(y, Xc).fit()

        y_pred_loo = np.zeros(n)
        for i in range(n):
            X_train = np.delete(Xc, i, axis=0)
            y_train = np.delete(y, i)
            X_test = Xc[i : i + 1, :]
            m = sm.OLS(y_train, X_train).fit()
            y_pred_loo[i] = m.predict(X_test).item()

        ss_tot = np.sum((y - np.mean(y)) ** 2)
        press = np.sum((y - y_pred_loo) ** 2)
        q2 = 1 - press / ss_tot if ss_tot > 0 else np.nan

        ss_res = np.sum(model.resid ** 2)
        k = Xc.shape[1]
        aic = n * np.log(ss_res / n) + 2 * k if ss_res > 0 else np.nan
        bic = n * np.log(ss_res / n) + k * np.log(n) if ss_res > 0 else np.nan

        return {
            "model": model,
            "y_pred": model.predict(Xc),
            "y_pred_loo": y_pred_loo,
            "R2": model.rsquared,
            "Adj_R2": model.rsquared_adj,
            "Q2": q2,
            "AIC": aic,
            "BIC": bic,
            "coeffs": model.params,
            "pvalues": model.pvalues,
            "X": Xc,
        }

    @staticmethod
    def linear_regression_stats(x, y):
        slope, intercept, r, p, _ = linregress(x, y)
        return slope, intercept, r, p


class DescriptorDiagnostics:

    @staticmethod
    def pairwise_r(df, a, b):
        if a not in df.columns or b not in df.columns:
            return np.nan
        sub = df[[a, b]].dropna()
        if len(sub) < 5:
            return np.nan
        sd_a = sub[a].std()
        sd_b = sub[b].std()
        if sd_a == 0 or sd_b == 0:
            return np.nan
        return float(np.corrcoef(sub[a].values, sub[b].values)[0, 1])

    @staticmethod
    def correlation_matrix(df, descriptors, method="pearson"):
        cols = [c for c in descriptors if c in df.columns]
        return df[cols].corr(method=method)

    @staticmethod
    def collinear_pairs(df, descriptors, threshold=0.85):
        cols = [c for c in descriptors if c in df.columns]
        if len(cols) < 2:
            return []
        corr = df[cols].corr().abs()
        out = []
        for i, a in enumerate(cols):
            for b in cols[i + 1:]:
                r = corr.loc[a, b]
                if np.isfinite(r) and r >= threshold:
                    out.append((a, b, float(r)))
        return sorted(out, key=lambda x: -x[2])


class ModelUtils:

    @staticmethod
    def compute_vif(df, descriptor_names):
        X = sm.add_constant(df[list(descriptor_names)])
        vif = pd.DataFrame(
            {
                "Predictor": X.columns,
                "VIF": [
                    variance_inflation_factor(X.values, i) for i in range(X.shape[1])
                ],
            }
        )
        print("\nVIF")
        print(vif)
        return vif


class Reporter:

    @staticmethod
    def print_full_model(df, target_name, descriptor_names):
        X = sm.add_constant(df[list(descriptor_names)])
        y = df[target_name].values
        model = sm.OLS(y, X).fit()
        print(f"\nFull model for {target_name}:")
        print(model.summary().tables[1])
        return model