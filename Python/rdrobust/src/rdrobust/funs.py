#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Rdrobust module

Created on Sat Jun  5 14:07:58 2021

@author: rmasini
"""

import numpy as np
import pandas as pd
import math
import io
from contextlib import redirect_stdout
from scipy.linalg import cho_factor, cho_solve

try:
    from numba import njit
    _NB_AVAILABLE = True
except ImportError:
    _NB_AVAILABLE = False

    def njit(*args, **kwargs):
        if len(args) == 1 and callable(args[0]):
            return args[0]
        return lambda f: f


# ------------------------------------------------------------------ options --
#
# Shared normalization and whitelists for the string-valued options, mirroring
# rdrobust_norm_opt() / rdrobust_valid in the R package's functions.R.
#
# Every entry point must normalize BEFORE any branch reads the option.
# Normalizing late is not cosmetic: rdplot() used to derive its kernel label
# before lowercasing, so kernel="TRI" estimated with the triangular kernel but
# reported "Uniform".

RD_VALID = {
    "kernel":     ['uni', 'uniform', 'tri', 'triangular', 'epa', 'epanechnikov', ''],
    "bwselect":   ['mserd', 'msetwo', 'msesum', 'msecomb1', 'msecomb2',
                   'cerrd', 'certwo', 'cersum', 'cercomb1', 'cercomb2', ''],
    "vce":        ['nn', 'hc0', 'hc1', 'hc2', 'hc3', 'cr1', 'cr2', 'cr3', ''],
    "masspoints": ['check', 'adjust', 'off', ''],
    "binselect":  ['es', 'espr', 'esmv', 'esmvpr',
                   'qs', 'qspr', 'qsmv', 'qsmvpr', ''],
}


def norm_opt(value):
    """Trim and lowercase a string option; pass non-strings through unchanged.

    None and False are sentinels used by masspoints, so they must survive.
    """
    if isinstance(value, str):
        return value.strip().lower()
    return value


def bw_guard(bws, what="bandwidth"):
    """Raise an informative error on a degenerate bandwidth cascade.

    When the running variable has too little variation (typically a handful of
    mass points) the V/B pilot quantities collapse and the selected bandwidth
    comes out NaN or non-positive. Stata has printed a diagnostic for this
    since forever (rdbwselect.ado:486,556,557); R and Python had no
    counterpart, so rdbwselect() returned h = NaN silently and rdrobust() then
    died with an unrelated-looking error deep in the fit.
    """
    arr = np.asarray(bws, dtype=float)
    if np.all(np.isfinite(arr)) and np.all(arr > 0):
        return True
    raise Exception(
        f"Not enough variability in the running variable to compute the {what}. "
        "Check for mass points with masspoints='check'; if the running variable "
        "is discrete, an RD design may not be identified at this sample size."
    )


def check_opt(value, what):
    """Raise if `value` is outside the whitelist for `what`."""
    if isinstance(value, str) and value in RD_VALID[what]:
        return value
    allowed = ", ".join(v for v in RD_VALID[what] if v)
    raise Exception(
        f"{what} incorrectly specified (received '{value}'); allowed: {allowed}."
    )


@njit(cache=True)
def _nn_residuals_jit(X, y, T, Z, dups, dupsid, matches, dT, dZ, n):
    """Inner loop of the NN-style variance helper.

    Pure-numeric kernel for `vce='nn'`. JIT-compiled when numba is
    installed; otherwise runs as-is in Python (slower but correct).
    All arrays are 1-D except Z which is (n, dZ); T and Z are dummy
    arrays of zeros when not used (caller guards with dT / dZ).
    """
    res = np.zeros((n, 1 + dT + dZ))
    nn_tol_eps = np.sqrt(np.finfo(np.float64).eps)
    for pos in range(n):
        rpos = dups[pos] - dupsid[pos]
        lpos = dupsid[pos] - 1
        cap = matches if matches < n - 1 else n - 1
        while lpos + rpos < cap:
            if pos - lpos - 1 < 0:
                rpos += dups[pos + rpos + 1]
            elif pos + rpos + 1 >= n:
                lpos += dups[pos - lpos - 1]
            else:
                dleft = X[pos] - X[pos - lpos - 1]
                dright = X[pos + rpos + 1] - X[pos]
                nn_tol = (dleft if dleft > dright else dright) * nn_tol_eps
                if dleft - dright > nn_tol:
                    rpos += dups[pos + rpos + 1]
                elif dright - dleft > nn_tol:
                    lpos += dups[pos - lpos - 1]
                else:
                    rpos += dups[pos + rpos + 1]
                    lpos += dups[pos - lpos - 1]
        lo = pos - lpos
        hi = pos + rpos + 1
        Ji = (hi - lo) - 1
        sf = (Ji / (Ji + 1)) ** 0.5
        s_y = 0.0
        for j in range(lo, hi):
            s_y += y[j]
        s_y -= y[pos]
        res[pos, 0] = sf * (y[pos] - s_y / Ji)
        if dT == 1:
            s_T = 0.0
            for j in range(lo, hi):
                s_T += T[j]
            s_T -= T[pos]
            res[pos, 1] = sf * (T[pos] - s_T / Ji)
        for i in range(dZ):
            s_Z = 0.0
            for j in range(lo, hi):
                s_Z += Z[j, i]
            s_Z -= Z[pos, i]
            res[pos, 1 + dT + i] = sf * (Z[pos, i] - s_Z / Ji)
    return res


def resolve_name(arg, data, argname):
    """If `arg` is a column-name string and `data` is a DataFrame, return
    the corresponding column as a pandas Series. A list/tuple of names
    returns a DataFrame slice. Anything else passes through unchanged.
    """
    if arg is None:
        return None
    if isinstance(arg, str):
        if data is None:
            raise ValueError(
                f"String `{argname}` requires `data = ` (a pandas DataFrame)."
            )
        if arg not in data.columns:
            raise ValueError(
                f"Column {arg!r} not found in `data` (for `{argname}`)."
            )
        return data[arg]
    if (isinstance(arg, (list, tuple))
            and len(arg) > 0 and all(isinstance(c, str) for c in arg)):
        if data is None:
            raise ValueError(
                f"Character `{argname}` requires `data = ` (a pandas DataFrame)."
            )
        missing = [c for c in arg if c not in data.columns]
        if missing:
            raise ValueError(f"Column(s) not found in `data`: {missing}")
        return data[list(arg)]
    return arg


def resolve_covs(covs, data, argname='covs'):
    """Normalize the `covs` argument into a pandas DataFrame / 2-D array.

    Accepted forms:
      - None                                    -> None
      - str starting with '~' (formula)         -> model matrix via formulaic
                                                   (preferred) or patsy. The
                                                   intercept column, if
                                                   present, is dropped. NaN
                                                   rows are preserved so
                                                   downstream complete_cases
                                                   does the masking.
      - str or list/tuple of str (column names) -> resolve_name passthrough.
      - anything else (ndarray/DataFrame/etc.)  -> returned unchanged.
    """
    if covs is None:
        return None
    if isinstance(covs, (list, tuple)) and len(covs) == 0:
        raise ValueError(
            f"`{argname}` is empty. Supply at least one column name, "
            f"or omit `{argname}`."
        )
    if hasattr(covs, 'shape') and len(getattr(covs, 'shape', ())) >= 1 \
            and 0 in covs.shape:
        raise ValueError(
            f"`{argname}` has zero columns/rows. Supply at least one "
            f"covariate, or omit `{argname}`."
        )
    if isinstance(covs, str) and covs.strip().startswith('~'):
        if data is None:
            raise ValueError(
                f"Formula `{argname}` requires `data = ` (a pandas DataFrame)."
            )
        try:
            from formulaic import Formula
            mm = Formula(covs).get_model_matrix(data, na_action='ignore')
            df = mm if isinstance(mm, pd.DataFrame) else pd.DataFrame(mm)
        except ImportError:
            try:
                from patsy import dmatrix, NAAction
                df = dmatrix(covs, data, return_type='dataframe',
                             NA_action=NAAction(NA_types=[]))
            except ImportError:
                raise ImportError(
                    f"Formula `{argname}` requires `formulaic` or `patsy`. "
                    "Install via `pip install rdrobust[formula]` or "
                    "`pip install formulaic`."
                )
        drop = [c for c in df.columns if str(c).lower() in
                ('intercept', '(intercept)')]
        if drop:
            df = df.drop(columns=drop)
        return df
    return resolve_name(covs, data, argname)


def resolve_data_args(data, **kwargs):
    """Bulk-resolve a set of column-name args against `data`.

    Returns a dict mapping each kwarg name to the resolved value. If
    `data is None`, every value is passed through unchanged. Use as:

        loc = resolve_data_args(data, y=y, x=x, cluster=cluster, ...)
        y, x, cluster = loc['y'], loc['x'], loc['cluster']
    """
    if data is None:
        return kwargs
    return {name: resolve_name(val, data, name) for name, val in kwargs.items()}


def _capture_repr(print_func):
    buffer = io.StringIO()
    with redirect_stdout(buffer):
        print_func()
    return buffer.getvalue().rstrip()


class rdrobust_output:
    def __init__(self, Estimate, bws, coef, se, z, pv, ci, beta_p_l, beta_p_r,
                 V_cl_l, V_cl_r, V_rb_l, V_rb_r, N, N_h, N_b, M,
                 tau_cl, tau_bc, c, p, q, bias, kernel, all,
                 vce, bwselect, level, masspoints,
                 rdmodel=None, n_clust=None, n_clust_l=None, n_clust_r=None, coef_covs=None,
                 tau_T=None, se_T=None, z_T=None, pv_T=None, ci_T=None,
                 beta_T_p_l=None, beta_T_p_r=None):

        self.Estimate = Estimate
        self.bws = bws
        self.coef = coef
        self.se = se
        self.z = z
        self.pv = pv
        self.ci = ci
        self.beta_p_l = beta_p_l
        self.beta_p_r = beta_p_r
        self.V_cl_l = V_cl_l
        self.V_cl_r = V_cl_r
        self.V_rb_l = V_rb_l
        self.V_rb_r = V_rb_r
        self.N = N
        self.N_h = N_h
        self.N_b = N_b
        self.M = M
        self.tau_cl = tau_cl
        self.tau_bc = tau_bc
        self.c = c
        self.p = p
        self.q = q
        self.bias = bias
        self.kernel = kernel
        self.all = all
        self.vce = vce
        self.bwselect = bwselect
        self.level = level
        self.masspoints = masspoints
        self.rdmodel = rdmodel
        self.n_clust = n_clust
        self.n_clust_l = n_clust_l
        self.n_clust_r = n_clust_r
        self.coef_covs = coef_covs
        # First-stage (T) outputs for fuzzy designs; None for sharp designs.
        self.tau_T = tau_T
        self.se_T = se_T
        self.z_T = z_T
        self.pv_T = pv_T
        self.ci_T = ci_T
        self.beta_T_p_l = beta_T_p_l
        self.beta_T_p_r = beta_T_p_r

    def __repr__(self):
        return _capture_repr(self._repr_print)

    __str__ = __repr__

    def _repr_print(self):
        print('Call: rdrobust')
        fw = 30
        fw_r = 14

        # Model description
        if self.rdmodel is not None:
            print('')
            print(self.rdmodel)

        print('')
        print('Number of Observations:'.ljust(fw),
              str(self.N[0]+self.N[1]).rjust(fw_r))
        print('Polynomial Order Est. (p):'.ljust(fw), str(self.p).rjust(fw_r))
        print('Polynomial Order Bias (q):'.ljust(fw), str(self.q).rjust(fw_r))
        print('Kernel:'.ljust(fw), str(self.kernel).rjust(fw_r))
        print('Bandwidth Selection:'.ljust(fw), str(self.bwselect).rjust(fw_r))
        print('Var-Cov Estimator:'.ljust(fw), str(self.vce).rjust(fw_r))
        print('')

        # Table Sides
        fw_n = 25
        fw_l = 10
        fw_r = 10
        print(''.ljust(fw_n),'Left'.rjust(fw_l), 'Right'.rjust(fw_r))
        print('-'*(fw_n + fw_l + fw_r + 3))
        print('Number of Observations'.ljust(fw_n),
              str(self.N[0]).rjust(fw_l),
              str(self.N[1]).rjust(fw_r))
        print('Number of Unique Obs.'.ljust(fw_n),
              str(self.M[0]).rjust(fw_l),
              str(self.M[1]).rjust(fw_r))
        print('Number of Effective Obs.'.ljust(fw_n),
              str(self.N_h[0]).rjust(fw_l),
              str(self.N_h[1]).rjust(fw_r))
        print('Bandwidth Estimation'.ljust(fw_n),
              str(round(self.bws.iloc[0,0],3)).rjust(fw_l),
              str(round(self.bws.iloc[0,1],3)).rjust(fw_r))
        print('Bandwidth Bias'.ljust(fw_n),
              str(round(self.bws.iloc[1,0],3)).rjust(fw_l),
              str(round(self.bws.iloc[1,1],3)).rjust(fw_r))
        print('rho (h/b)'.ljust(fw_n),
              str(round(self.bws.iloc[0,0]/self.bws.iloc[1,0],3)).rjust(fw_l),
              str(round(self.bws.iloc[0,1]/self.bws.iloc[1,1],3)).rjust(fw_l))
        if self.n_clust is not None:
            # Per-side cluster counts (Left / Right)
            n_l = self.n_clust_l if self.n_clust_l is not None else self.n_clust
            n_r = self.n_clust_r if self.n_clust_r is not None else self.n_clust
            print('Number of Clusters'.ljust(fw_n),
                  str(n_l).rjust(fw_l),
                  str(n_r).rjust(fw_r))
        print('')

        # Table Estimation
        fw_l = 15
        fw_c = 8
        fw_ci = 18
        n_dec = 3
        print('Method'.ljust(fw_l),'Coef.'.rjust(fw_c),
              'S.E.'.rjust(fw_c),'z-stat'.rjust(fw_c),
              'P>|z|'.rjust(fw_c), (str(self.level) + '% CI').center(fw_ci))
        print('-'*73)

        if self.all is None: method_id = (0,2)
        else: method_id = (0,1,2)
        for j in method_id:
            if j==0:
                print(self.coef.index[j].ljust(fw_l),
                      str(round(self.coef.iloc[j].item(),n_dec)).rjust(fw_c),
                      str(round(self.se.iloc[j].item(),n_dec)).rjust(fw_c),
                      str(round(self.z.iloc[j].item(),n_dec)).rjust(fw_c),
                      ("{:.3e}".format(self.pv.iloc[j].item())).rjust(fw_c+3),
                      ('[' + str(round(self.ci.iloc[j,0].item(),n_dec)) + ', ' + str(round(self.ci.iloc[j,1].item(),n_dec)) + ']').rjust(fw_ci))
            else:
                if self.all:
                    print(self.coef.index[j].ljust(fw_l),
                      str(round(self.coef.iloc[j].item(),n_dec)).rjust(fw_c),
                      str(round(self.se.iloc[j].item(),n_dec)).rjust(fw_c),
                      str(round(self.z.iloc[j].item(),n_dec)).rjust(fw_c),
                      ("{:.3e}".format(self.pv.iloc[j].item())).rjust(fw_c+3),
                      ('[' + str(round(self.ci.iloc[j,0].item(),n_dec)) + ', ' + str(round(self.ci.iloc[j,1].item(),n_dec)) + ']').rjust(fw_ci))
                else:
                    print(self.coef.index[j].ljust(fw_l),
                      '-'.rjust(fw_c),
                      '-'.rjust(fw_c),
                      str(round(self.z.iloc[j].item(),n_dec)).rjust(fw_c),
                      ("{:.3e}".format(self.pv.iloc[j].item())).rjust(fw_c+3),
                      ('[' + str(round(self.ci.iloc[j,0].item(),n_dec)) + ', ' + str(round(self.ci.iloc[j,1].item(),n_dec)) + ']').rjust(fw_ci))

        # First-stage (T) panel for fuzzy designs, mirroring R's print.rdrobust.
        if self.tau_T is not None:
            print('')
            print('First-Stage Estimates.')
            print('Method'.ljust(fw_l),'Coef.'.rjust(fw_c),
                  'S.E.'.rjust(fw_c),'z-stat'.rjust(fw_c),
                  'P>|z|'.rjust(fw_c), (str(self.level) + '% CI').center(fw_ci))
            print('-'*73)
            for j in method_id:
                if j == 0:
                    print(self.tau_T.index[j].ljust(fw_l),
                      str(round(self.tau_T.iloc[j].item(), n_dec)).rjust(fw_c),
                      str(round(self.se_T.iloc[j].item(), n_dec)).rjust(fw_c),
                      str(round(self.z_T.iloc[j].item(),  n_dec)).rjust(fw_c),
                      ("{:.3e}".format(self.pv_T.iloc[j].item())).rjust(fw_c+3),
                      ('[' + str(round(self.ci_T.iloc[j,0].item(), n_dec)) + ', '
                           + str(round(self.ci_T.iloc[j,1].item(), n_dec)) + ']').rjust(fw_ci))
                else:
                    if self.all:
                        print(self.tau_T.index[j].ljust(fw_l),
                          str(round(self.tau_T.iloc[j].item(), n_dec)).rjust(fw_c),
                          str(round(self.se_T.iloc[j].item(), n_dec)).rjust(fw_c),
                          str(round(self.z_T.iloc[j].item(),  n_dec)).rjust(fw_c),
                          ("{:.3e}".format(self.pv_T.iloc[j].item())).rjust(fw_c+3),
                          ('[' + str(round(self.ci_T.iloc[j,0].item(), n_dec)) + ', '
                               + str(round(self.ci_T.iloc[j,1].item(), n_dec)) + ']').rjust(fw_ci))
                    else:
                        print(self.tau_T.index[j].ljust(fw_l),
                          '-'.rjust(fw_c),
                          '-'.rjust(fw_c),
                          str(round(self.z_T.iloc[j].item(),  n_dec)).rjust(fw_c),
                          ("{:.3e}".format(self.pv_T.iloc[j].item())).rjust(fw_c+3),
                          ('[' + str(round(self.ci_T.iloc[j,0].item(), n_dec)) + ', '
                               + str(round(self.ci_T.iloc[j,1].item(), n_dec)) + ']').rjust(fw_ci))

        return ''

class rdplot_output:
    def __init__(self, coef, rdplot, vars_bins, vars_poly, J, J_IMSE, J_MV,
                 scale, rscale, bin_avg, bin_med, p, c, h, N, N_h,
                 binselect, kernel, coef_covs=None):
        self.coef = coef
        self.rdplot = rdplot
        self.vars_bins = vars_bins
        self.vars_poly = vars_poly
        self.J = J
        self.J_IMSE = J_IMSE
        self.J_MV = J_MV
        self.scale = scale
        self.rscale = rscale
        self.bin_avg = bin_avg
        self.bin_med = bin_med
        self.p = p
        self.c = c
        self.h = h
        self.N = N
        self.N_h = N_h
        self.binselect = binselect
        self.kernel = kernel
        self.coef_covs = coef_covs
        
    def __repr__(self):
        return _capture_repr(self._repr_print)

    __str__ = __repr__

    def _repr_print(self):
        print('Call: rdplot')
        fw = 30
        fw_r = 14
        print('Number of Observations:'.ljust(fw),
              str(self.N[0]+self.N[1]).rjust(fw_r))
        print('Kernel:'.ljust(fw), str(self.kernel).rjust(fw_r))
        print('Polynomial Order Est. (p):'.ljust(fw), str(self.p).rjust(fw_r))
        print('')
        # Table Sides
        fw_n = 25
        fw_l = 10
        fw_r = 10
        nd = 3
        print(''.ljust(fw_n),'Left'.rjust(fw_l), 'Right'.rjust(fw_r))
        print('-'*(fw_n + fw_l + fw_r + 3))
        print('Number of Observations'.ljust(fw_n),
              str(self.N[0]).rjust(fw_l),
              str(self.N[1]).rjust(fw_r))
        print('Number of Effective Obs'.ljust(fw_n),
              str(self.N_h[0]).rjust(fw_l),
              str(self.N_h[1]).rjust(fw_r))
        print('Bandwidth poly. fit (h)'.ljust(fw_n),
              str(round(self.h[0],nd)).rjust(fw_l),
              str(round(self.h[1],nd)).rjust(fw_r))
        print('Number of bins scale'.ljust(fw_n),
              str(self.scale[0]).rjust(fw_l),
              str(self.scale[1]).rjust(fw_r))
        print('Bins Selected'.ljust(fw_n),
              str(self.J[0]).rjust(fw_l),
              str(self.J[1]).rjust(fw_r))
        print('Average Bin Length'.ljust(fw_n),
              str(round(self.bin_avg[0], nd)).rjust(fw_l),
              str(round(self.bin_avg[1], nd)).rjust(fw_r))
        print('Median Bin Length'.ljust(fw_n),
              str(round(self.bin_med[0], nd)).rjust(fw_l),
              str(round(self.bin_med[1], nd)).rjust(fw_r))
        print('IMSE-optimal bins'.ljust(fw_n),
              str(round(self.J_IMSE[0], nd)).rjust(fw_l),
              str(round(self.J_IMSE[1], nd)).rjust(fw_r))
        print('Mimicking Variance bins'.ljust(fw_n),
              str(round(self.J_MV[0], nd)).rjust(fw_l),
              str(round(self.J_MV[1], nd)).rjust(fw_r))
        print('')
        print('Relative to IMSE-optimal:'.ljust(fw_n))
        print('Implied scale'.ljust(fw_n),
              str(round(self.rscale[0], nd)).rjust(fw_l),
              str(round(self.rscale[1], nd)).rjust(fw_r))
        print('WIMSE variance weight'.ljust(fw_n),
              str(round(1/(1+self.rscale[0]**3),nd)).rjust(fw_l),
              str(round(1/(1+self.rscale[1]**3),nd)).rjust(fw_r))
        print('WIMSE bias weight'.ljust(fw_n),
              str(round(self.rscale[0]**3/(1+self.rscale[0]**3),nd)).rjust(fw_l),
              str(round(self.rscale[1]**3/(1+self.rscale[1]**3),nd)).rjust(fw_r))
        return ''

class rdbwselect_output:
    def __init__(self, bws, bwselect, kernel, p, q, c,
                 N, N_h, M, vce, masspoints):
        self.bws = bws
        self.bwselect = bwselect
        self.kernel = kernel
        self.p = p
        self.q = q
        self.c = c
        self.N = N
        self.N_h = N_h
        self.M = M
        self.vce = vce
        self.masspoints = masspoints
    
    def __repr__(self):
        return _capture_repr(self._repr_print)

    __str__ = __repr__

    def _repr_print(self, nd = 3):
        fw = 30
        fw_r = 14
        print('Call: rdbwselect')
        print('Number of Observations:'.ljust(fw),
              str(self.N[0]+self.N[1]).rjust(fw_r))
        print('Polynomial Order Est. (p):'.ljust(fw), str(self.p).rjust(fw_r))
        print('Polynomial Order Bias (q):'.ljust(fw), str(self.q).rjust(fw_r))
        print('Kernel:'.ljust(fw), str(self.kernel).rjust(fw_r))
        print('Bandwidth Selection:'.ljust(fw), str(self.bwselect).rjust(fw_r))
        print('Var-Cov Estimator:'.ljust(fw), str(self.vce).rjust(fw_r))
        print('')
        print(self.bws.round(nd))
        return ''
        
def tomat(x):
    return x.reshape(len(x),-1);

def ncol(x):
    try: d = x.shape[1]
    except: d = 1
    return d;

def crossprod(x, y = None):
    if y is None: return np.matmul(x.T,x)
    else: return np.matmul(x.T,y)

def quantile_type2(x, probs):
    """Hyndman-Fan type 2 quantiles, matching R's quantile(..., type=2)."""
    x = np.sort(np.asarray(x, dtype=float).reshape(-1))
    n = x.size
    if n == 0:
        raise ValueError("cannot compute quantiles of an empty array")

    probs_arr = np.asarray(probs, dtype=float)
    scalar = probs_arr.ndim == 0
    probs_flat = probs_arr.reshape(-1)
    out = np.empty(probs_flat.size, dtype=float)

    for idx, prob in enumerate(probs_flat):
        if prob <= 0:
            out[idx] = x[0]
        elif prob >= 1:
            out[idx] = x[-1]
        else:
            h = n * prob
            j = int(np.floor(h))
            if h == j:
                out[idx] = 0.5 * (x[j - 1] + x[j])
            else:
                out[idx] = x[j]

    if scalar:
        return out[0]
    return out.reshape(probs_arr.shape)

def _vander(u, p):
    """Q1: build Vandermonde [1, u, u^2, ..., u^p] via successive
    multiplication. Avoids np.power on every column and reuses memory."""
    u = np.asarray(u).reshape(-1)
    n = u.size
    out = np.empty((n, p + 1))
    out[:, 0] = 1.0
    if p >= 1:
        for j in range(1, p + 1):
            out[:, j] = out[:, j - 1] * u
    return out


def _build_cluster_idx(C_flat):
    """Build the per-cluster row-index list once. T3 helper: callers
    that invoke rdrobust_vce multiple times with the same C should cache
    the result of this and pass it via cluster_idx=."""
    clusters = np.unique(C_flat)
    sort_idx = np.argsort(C_flat)
    C_sorted = C_flat[sort_idx]
    split_pts = np.searchsorted(C_sorted, clusters, side='right')
    start_pts = np.concatenate([[0], split_pts[:-1]])
    return [sort_idx[start_pts[i]:split_pts[i]] for i in range(len(clusters))]

def nanmat(n, m = None):
    # Create a (n x m) matrix of NaN
    if m is None: M = np.empty((n,))
    else: M = np.empty((n,m,))    
    M.fill(np.nan)
    return M;

def inv_chol(x):
    # Inverse of a symmetric positive-definite matrix via Cholesky + triangular solve.
    # No check is made if x is indeed positive definite!
    c, low = cho_factor(x, lower=True)
    return cho_solve((c, low), np.eye(x.shape[0]))

def inv_chol_or_pinv(x):
    # R's qrXXinv(): Cholesky, falling back to a generalized inverse when the
    # factorization fails. Used for the bandwidth pilots, whose identification
    # is checked beforehand by counting distinct values of x.
    try:
        return inv_chol(x)
    except np.linalg.LinAlgError:
        return np.linalg.pinv(x)
        
def qrXXinv(x):
    return inv_chol(crossprod(x,x))

def complete_cases(x):
    return np.all(np.invert(np.isnan(x)), axis = 1)

def covs_drop_fun(z, tol=1e-7):
    """Drop collinear columns from `z`, taking them in order as R does: those
    that keep up to `tol` of their norm net of the columns before them. The
    units do not matter.

    The triangular factor `r` of `z` is small and its columns have the same
    norms and cross products. numpy's QR is orders of magnitude faster than
    scipy's column-pivoted QR for tall-thin matrices.
    """
    r = np.linalg.qr(np.asarray(z, dtype=float), mode="r")
    q, keep = np.zeros((len(r),0)), []
    for j in range(ncol(r)):
        e = r[:,j]
        for _ in range(2):
            e = e - np.matmul(q,np.matmul(q.T,e))
        if np.linalg.norm(e) > tol*np.linalg.norm(r[:,j]):
            q = np.column_stack((q,e/np.linalg.norm(e)))
            keep.append(j)
    return z if len(keep) == ncol(z) else z[:,keep]

def covs_net(D, R, W, invG):
    """Residuals of the columns of `D` from the polynomial `R`, times the square
    root of the weights. The second pass takes out what rounding left in the
    first."""
    W = W.reshape(-1,1)
    for _ in range(2):
        D = D - np.matmul(R,np.matmul(invG,crossprod(R*W,D)))
    return D*np.sqrt(W)

def covs_coef(E, Z, W, tol=1e-15):
    """Coefficients of the covariates `Z`, from `E` = covs_net() of the outcome,
    the treatment (if fuzzy) and `Z`.

    Each covariate is divided by its size, the root mean square of its values
    other than 0, so that none is left out because of its units. A combination of
    covariates gets no coefficient if its mean square net of the polynomial is up
    to `tol`. With collinear covariates rounding leaves far less than that there,
    but more in Z'WZ net of the polynomial.
    """
    W  = W.reshape(-1,1)
    dY = ncol(E) - ncol(Z)
    size = np.sqrt(np.sum(W*Z*Z, axis=0)/np.maximum(np.sum(W*(Z!=0), axis=0), np.finfo(float).tiny))
    size[size==0] = 1
    u, d, vt = np.linalg.svd(E[:,dY:]/size, full_matrices=False)
    keep = d**2 > tol*np.sum(W)
    return np.matmul(vt[keep,:].T/size.reshape(-1,1), crossprod(u[:,keep],E[:,:dY])/d[keep].reshape(-1,1))
    
def rdrobust_kweight(X, c, h, kernel):
    
    u = (X-c)/h
    if kernel=="epanechnikov" or kernel=="epa":
        w = (0.75*(1-u**2)*(abs(u)<=1))/h
    elif kernel=="uniform" or kernel=="uni":
         w = (0.5*(abs(u)<=1))/h
    else:
        w = ((1-abs(u))*(abs(u)<=1))/h
    return w

def rdrobust_res(X, y, T, Z, m, hii, vce, matches, dups, dupsid, d,
                 crv3=False, crv2=False, has_cluster=False, n_df=None):

    n = len(y)
    dT = dZ =  0
    if T is not None:
        dT = 1
    if Z is not None:
        dZ = ncol(Z)
    res = nanmat(n,1+dT+dZ)
    if vce=="nn":
        X_arr = np.ascontiguousarray(X, dtype=np.float64).ravel()
        y_arr = np.ascontiguousarray(y, dtype=np.float64).ravel()
        T_arr = (np.ascontiguousarray(T, dtype=np.float64).ravel()
                 if T is not None else np.zeros(n, dtype=np.float64))
        Z_arr = (np.ascontiguousarray(Z, dtype=np.float64).reshape(n, dZ)
                 if Z is not None else np.zeros((n, 0), dtype=np.float64))
        # Count tied scores among the observations received here. The counts
        # passed in come from the full sample, which also has any zero-weight
        # observations that were dropped from X, and would make the search step
        # past the ties.
        starts     = np.flatnonzero(np.r_[True, X_arr[1:] != X_arr[:-1]])
        lengths    = np.diff(np.r_[starts, n])
        dups_arr   = np.repeat(lengths, lengths).astype(np.int64)
        dupsid_arr = (np.arange(n) - np.repeat(starts, lengths) + 1).astype(np.int64)
        res = _nn_residuals_jit(X_arr, y_arr, T_arr, Z_arr,
                                dups_arr, dupsid_arr,
                                int(matches), int(dT), int(dZ), int(n))
    elif crv3 or crv2:
        # CRV2/CRV3 mode: return raw (unweighted) residuals.
        # Cluster-level hat-matrix adjustment is handled in rdrobust_vce.
        m = m.reshape(-1,ncol(m))
        res[:,0] = y - m[:,0]
        if dT==1: res[:,1] = T - m[:,1]
        if dZ>0:
            for i in range(dZ):
                res[:,1+dT+i] = Z[:,i] - m[:,1+dT+i]
    else:

        if vce=="hc0": w = 1
        elif vce=="hc1":
            n_df = n if n_df is None else n_df
            w = np.nan
            if has_cluster:
                w = 1
            elif n_df > d:
                w = np.sqrt(n_df/(n_df-d))
        elif vce=="hc2":
            hii = hii.reshape(-1)
            w = np.sqrt(1/np.maximum(1-hii, 1e-8))
        else:
            hii = hii.reshape(-1)
            w = 1/np.maximum(1-hii, 1e-8)
        m = m.reshape(-1,ncol(m))
        res[:,0] = w*(y-m[:,0])
        if dT==1: res[:,1] = w*(T-m[:,1])
        if dZ>0:
           for i in range(dZ):
               res[:,1+dT+i] = w*(Z[:,i]- m[:,1+dT+i])

    return res

def rdrobust_vce(d, s, RX, res, C, invG=None, sqrtRX=None, crv2=False,
                 k_override=None, cluster_idx=None, n_df=None, g_df=None):
    # k_override: when supplied, overrides the (n-1)/(n-k) df correction's k
    # for CR1. Used when RX is a "score-like" matrix (e.g. Q_q) whose ncol is
    # smaller than the effective number of regressors estimated. Without it,
    # CR1 at h!=b under cluster used k=p+1 from ncol(Q_q), inconsistent with
    # the q-regression direct path at h=b which uses k=q+1.
    # cluster_idx: optional precomputed (sort_idx, start_pts, split_pts).
    # When supplied, skips the per-call np.argsort/np.searchsorted on C.
    # Used by callers that invoke rdrobust_vce multiple times with the same C.
    # Note: k is the matrix dimension; k_df is what enters the df correction.
    k    = ncol(RX)
    k_df = k if k_override is None else k_override
    M = np.zeros((k,k))

    if C is None:
        w = 1
        if d==0:
            M  = crossprod(res*RX,res*RX)
        else:
            # T4: Σᵢⱼ sᵢsⱼ rᵢrⱼ factors as (Σₗ sₗ rₗ)². One weighted
            # crossprod instead of an (d+1)² Python loop. Algebra: with
            # r_comb[n] = Σₗ s[l]*res[n,l], we have
            #   sum_{i,j} s[i] s[j] res[:,i] res[:,j] = r_comb**2,
            # and crossprod(RX * r_comb.reshape(-1,1)) produces
            # sum_n r_comb[n]² · RX[n,:]ᵀ RX[n,:], which is the M we want.
            s_arr  = np.asarray(s).reshape(-1)
            r_comb = res @ s_arr
            M = crossprod(RX * r_comb.reshape(-1, 1))
    elif invG is not None:
        # CR2 and CR3. In units of sqrt(W) the regression that gave res has design
        # sqrtRX and weights 1, and its scores are sqrtRX too. No df correction.
        w = 1
        M = rdrobust_vce_qq_cluster(sqrtRX, sqrtRX, np.ones(len(sqrtRX)), invG,
                                    sqrtRX[:,0:1]*res, C, crv2=crv2, s=s, d=d,
                                    cluster_idx=cluster_idx)
    else:
        # Standard cluster-robust (CR1) with small-sample df correction
        C_flat = C.reshape(-1)
        # T3: use cached cluster_idx if supplied, else build once.
        cl_indices = _build_cluster_idx(C_flat) if cluster_idx is None else cluster_idx
        # For the conventional fit, the score array can include bias-window
        # rows with zero estimation weight. Use its supplied sample counts.
        n_df = len(C_flat) if n_df is None else n_df
        g_df = len(cl_indices) if g_df is None else g_df
        w = np.nan
        if n_df > k_df and g_df > 1:
            w = ((n_df-1)/(n_df-k_df))*(g_df/(g_df-1))

        if d==0:
            for ind in cl_indices:
                Xi = RX[ind,:]
                ri = res[ind,:]
                Xr = crossprod(Xi,ri).T
                M = M + crossprod(Xr,Xr)
        else:
            for ind in cl_indices:
                Xi = RX[ind,:]
                ri = res[ind,:]
                MHolder = np.zeros((1+d,k))
                for l in range(d+1):
                    MHolder[l,:] = crossprod(Xi,s[l]*ri[:,l]).T
                summedvalues = np.sum(MHolder, axis = 0)
                M = M + np.outer(summedvalues,summedvalues)

    return w*M


def rdrobust_vce_qq_cluster(Q, R_q, W_b, invG_q, res, C,
                            crv2=False, s=1, d=0, cluster_idx=None):
    """Meat M of the CR2 and CR3 cluster-robust variance, V = invG_p @ M @ invG_p.

    Q holds the scores of the estimate (Q_q for the bias-corrected one), res the
    residuals of the regression on R_q with weights W_b and inverse Gram matrix
    invG_q. The leverage is that of this regression, the matrix analog of hii in
    HC2/HC3: with H_gg = R_g invG_q R_g' W_g, the score of cluster g is
      CR2 (Bell & McCaffrey 2002):       Q_g' (I - H_gg)^(-1/2) e_g
      CR3 (Pustejovsky & Tipton 2018):   Q_g' (I - H_gg)^(-1)   e_g
    """
    if cluster_idx is None:
        cluster_idx = _build_cluster_idx(np.asarray(C).reshape(-1))
    M = np.zeros((Q.shape[1], Q.shape[1]))
    e = res[:,:1+d] @ np.reshape(s, (-1,1))

    # B'W_bB = I, so H_gg = B_g B_g' W_g in any units of x. B and e get a second
    # step each: a leverage close to 1 would multiply their rounding error.
    try:
        K = np.linalg.cholesky(invG_q)
    except np.linalg.LinAlgError:  # pinv() of a pilot fit
        ev, V = np.linalg.eigh(invG_q)
        K = V * np.sqrt(np.maximum(ev, 0))
    B  = R_q @ K
    WB = np.reshape(W_b, (-1,1)) * B
    B  = B @ (1.5*np.eye(B.shape[1]) - 0.5*(B.T @ WB))
    WB = np.reshape(W_b, (-1,1)) * B
    e  = e - B @ (WB.T @ e)

    for idx in cluster_idx:
        B_g  = B[idx,:]
        WB_g = WB[idx,:]
        # l: eigenvalues of I - B_g' W_g B_g. If one is 0, the regression has no
        # solution without cluster g. Then e_g is 0 in that direction and takes no
        # adjustment (generalized inverse).
        ev, V = np.linalg.eigh(B_g.T @ WB_g)
        l     = 1 - ev
        ok    = l > 1e-10
        f     = np.zeros((len(l),1))
        f[ok,0] = 1/(l[ok] + np.sqrt(l[ok]) if crv2 else l[ok])
        u     = V.T @ (WB_g.T @ e[idx])
        e_g   = e[idx] + B_g @ (V @ (f*u))
        score = Q[idx,:].T @ e_g
        M     = M + score @ score.T

    return M

def _rdrobust_bw_Vfit(Y, X, T, Z, C, W, c, o, nu, h_V,
                      vce, nnmatch, kernel, dups, dupsid, covs_drop_coll):
    """V-fit portion of rdrobust_bw. Returns (V_V, BConst, s).

    Depends only on (side-data, o, nu, h_V, vce). In rdbwselect h_V is a fixed
    pilot bandwidth shared across calls, so results can be cached by (o, nu).
    """
    crv3 = (vce=="crv3") and C is not None
    crv2 = (vce=="crv2") and C is not None

    dT = dZ = 0
    w = rdrobust_kweight(X, c, h_V, kernel)
    if not np.isscalar(W): w = W*w
    ind_V = w> 0
    eY = Y[ind_V]
    eX = X[ind_V]
    eW = w[ind_V]
    n_V = np.sum(ind_V)
    # A pilot with fewer distinct x than coefficients is not identified; the
    # caller turns this into an informative error (as in R and Stata).
    if len(np.unique(eX)) < o + 1:
        return np.nan, np.nan, 1
    D_V = eY.copy()
    R_V = _vander(eX - c, o)
    RWsq_V = R_V * np.sqrt(eW).reshape(-1,1)
    G_V    = crossprod(RWsq_V)
    invG_V = inv_chol_or_pinv(G_V)
    s = 1
    eT = eC = eZ = None
    if T is not None:
        dT = 1
        eT = T[ind_V]
        D_V = np.column_stack((D_V,eT))
    if Z is not None:
        dZ = ncol(Z)
        eZ = Z[ind_V,:]
        D_V = np.column_stack((D_V,eZ))
        U = crossprod(R_V*eW.reshape(-1,1),D_V)
        ZWD  = crossprod(eZ*eW.reshape(-1,1),D_V)
        colsZ = np.arange(1+dT, max(2+dT+dZ-1,2+dT))
        UiGU =  crossprod(U[:,colsZ],np.matmul(invG_V,U))
        ZWZ = ZWD[:,colsZ] - UiGU[:,colsZ]
        ZWY = ZWD[:,:(1+dT)] - UiGU[:,:(1+dT)]
        if covs_drop_coll == 1:
            gamma = covs_coef(covs_net(D_V, R_V, eW, invG_V), eZ, eW)
        else:
            gamma = np.matmul(inv_chol(ZWZ),ZWY)
        s = np.append(1, -gamma[:,0])

    if C is not None: eC =  C[ind_V]

    beta_V = np.matmul(invG_V,crossprod(R_V*eW.reshape(-1,1),D_V))
    if Z is None and T is not None:
        tau_Y = math.factorial(nu)*beta_V[nu,0]
        tau_T = math.factorial(nu)*beta_V[nu,1]
        s = np.array([1/tau_T , -(tau_Y/tau_T**2)])

    if Z is not None and T is not None:
        s_T = np.append(1, -gamma[:,1])
        beta_Y = np.append(beta_V[nu,0],beta_V[nu,colsZ])
        tau_Y = math.factorial(nu)*np.matmul(s, beta_Y)
        beta_T = np.append(beta_V[nu,1],beta_V[nu,colsZ])
        tau_T = math.factorial(nu)*np.matmul(s_T, beta_T)
        s = (np.hstack([1/tau_T , -(tau_Y/tau_T**2) ,
            -(1/tau_T)*gamma[:,0] + (tau_Y/tau_T**2)*gamma[:,1]]))

    dups_V = dupsid_V = hii = predicts_V = 0
    if vce == "nn":
        dups_V   = dups[ind_V]
        dupsid_V = dupsid[ind_V]

    if (vce in ("hc0","hc1","hc2","hc3")) and not crv3 and not crv2:
        predicts_V = np.matmul(R_V,beta_V)
        if vce=="hc2" or vce=="hc3":
            hii = np.sum(np.matmul(R_V,invG_V)*(R_V*eW.reshape(-1,1)), axis = 1).reshape(-1,1)
    elif crv3 or crv2:
        predicts_V = np.matmul(R_V,beta_V)

    sqrtRX_V  = RWsq_V if (crv3 or crv2) else None
    invG_V_c  = invG_V if (crv3 or crv2) else None
    res_V = (rdrobust_res(eX, eY, eT, eZ, predicts_V, hii, vce,
                          nnmatch, dups_V, dupsid_V, o+1,
                          crv3=crv3, crv2=crv2, has_cluster=C is not None))

    aux = rdrobust_vce(dT+dZ, s, R_V*eW.reshape(-1,1), res_V, eC,
                       invG=invG_V_c, sqrtRX=sqrtRX_V, crv2=crv2)
    V_V = np.matmul(np.matmul(invG_V,aux),invG_V)[nu,nu]

    v = crossprod(R_V*eW.reshape(-1,1),((eX-c)/h_V)**(o+1))
    Hp = np.zeros(o+1)
    for j in range(o+1): Hp[j] = h_V**j
    BConst = (Hp*np.matmul(invG_V,v))[nu]

    return V_V, BConst, s


def rdrobust_bw(Y, X, T, Z, C, W, c, o, nu, o_B, h_V, h_B, scale,
                 vce, nnmatch, kernel, dups, dupsid, covs_drop_coll,
                 _vcache=None):

    crv3 = (vce=="crv3") and C is not None
    crv2 = (vce=="crv2") and C is not None

    dT = 1 if T is not None else 0
    dZ = ncol(Z) if Z is not None else 0

    # Returned when a pilot fit is not identified (fewer distinct x than
    # coefficients, or an undefined pilot from the previous stage); bw_guard()
    # then reports it. These used to raise LinAlgError from the Cholesky.
    nan_out = (np.nan, np.nan, np.nan, 1/(2*o+3))

    key = (o, nu)
    if _vcache is not None and key in _vcache:
        V_V, BConst, s = _vcache[key]
    else:
        V_V, BConst, s = _rdrobust_bw_Vfit(Y, X, T, Z, C, W, c, o, nu, h_V,
                                           vce, nnmatch, kernel, dups, dupsid,
                                           covs_drop_coll)
        if _vcache is not None:
            _vcache[key] = (V_V, BConst, s)
    if not np.isfinite(V_V):
        return nan_out

    if not (np.isfinite(h_B) and h_B > 0):
        return nan_out
    w = rdrobust_kweight(X, c, h_B, kernel)
    if not np.isscalar(W): w = W*w
    ind = w> 0
    n_B = sum(ind)
    if len(np.unique(X[ind])) < o_B + 1:
        return nan_out
    eY = Y[ind]
    eX = X[ind]
    eW = w[ind]
    D_B = eY
    R_B = _vander(eX - c, o_B)
    RWsq_B = R_B * np.sqrt(eW).reshape(-1,1)
    G_B    = crossprod(RWsq_B)
    invG_B = inv_chol_or_pinv(G_B)

    eT = eC = eZ = None
    if T is not None:
        eT = T[ind]
        D_B = np.column_stack((D_B,eT))
    if Z is not None:
        eZ = Z[ind,:]
        D_B = np.column_stack((D_B,eZ))
    if C is not None:
        eC = C[ind]

    beta_B = np.matmul(invG_B,crossprod(R_B*eW.reshape(-1,1),D_B))
    BWreg=0
    if scale>0:
        e_B = np.zeros(o_B+1)
        e_B[o+1]=1
        dups_B = dupsid_B = hii = predicts_B = 0
        if vce=="nn":
            dups_B   = dups[ind]
            dupsid_B = dupsid[ind]
        if (vce in ("hc0","hc1","hc2","hc3")) and not crv3 and not crv2:
            predicts_B = np.matmul(R_B,beta_B)
            if vce=="hc2" or vce=="hc3":
                hii = np.sum(np.matmul(R_B,invG_B)*(R_B*eW.reshape(-1,1)), axis = 1).reshape(-1,1)
        elif crv3 or crv2:
            predicts_B = np.matmul(R_B,beta_B)

        sqrtRX_B = RWsq_B if (crv3 or crv2) else None
        invG_B_c = invG_B if (crv3 or crv2) else None
        res_B = (rdrobust_res(eX, eY, eT, eZ, predicts_B, hii, vce, nnmatch,
                              dups_B, dupsid_B, o_B+1,
                              crv3=crv3, crv2=crv2, has_cluster=C is not None))
        aux = rdrobust_vce(dT+dZ, s, R_B*eW.reshape(-1,1), res_B, eC,
                           invG=invG_B_c, sqrtRX=sqrtRX_B, crv2=crv2)
        V_B = np.matmul(np.matmul(invG_B,aux),invG_B)[o+1,o+1]
        BWreg = 3*BConst**2*V_B
    # The leading bias uses the coefficient of order o+1. It is the last one
    # only if o_B = o+1, that is, for the default q = p+1.
    B =  np.sqrt(2*(o+1-nu))*BConst*np.dot(s,beta_B[o+1])
    V = (2*nu+1)*h_V**(2*nu+1)*V_V
    R = scale*(2*(o+1-nu))*BWreg
    rate = 1/(2*o+3)

    return V, B, R, rate
