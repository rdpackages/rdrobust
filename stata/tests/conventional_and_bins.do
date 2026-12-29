* Run from stata/ with Stata 16 after building lrdrobust.mlib.
version 16.0
clear all
set more off
adopath ++ "."
mata: mata mlib index

set obs 1000
gen double x = (_n - 500.5)/100
gen double y = 1 + .2*x + 1.42*(x>=0) + sin(_n/3) + cos(_n/8)
gen long g = floor((_n-1)/10)
gen byte d = mod(_n,11) < cond(x>=0,8,4)
gen byte w = mod(_n,7)!=0
gen double z = cos(_n/5)

* PR 29. Independent local linear regressions with positive weight at h.
foreach method in hc1 cr1 {
    local vc = cond("`method'"=="cr1", "cr1 g", "hc1")
    local regvc = cond("`method'"=="cr1", "cluster g", "robust")
    quietly regress y x if x<0 & abs(x)<1.2, vce(`regvc')
    scalar vl = _se[_cons]^2
    quietly regress y x if x>=0 & abs(x)<1.2, vce(`regvc')
    scalar reference = sqrt(vl + _se[_cons]^2)
    foreach b in .8 1.2 3.8 {
        quietly rdrobust y x, h(1.2) b(`b') kernel(uniform) vce(`vc') nowarnings
        assert abs(e(se_tau_cl)-reference)<1e-10
    }
    local opts "fuzzy(d) weights(w) h(1.2 1.6) kernel(uniform) vce(`vc')"
    quietly rdrobust y x, `opts' b(1.2 1.6)
    scalar cl0 = e(se_tau_cl)
    scalar first0 = e(se_tau_T_cl)
    quietly rdrobust y x, `opts' b(3.2 3.8) nowarnings
    assert abs(e(se_tau_cl)-cl0)<1e-10
    assert abs(e(se_tau_T_cl)-first0)<1e-10
}

* PR 31. Bin means are observed means even with covariates.
foreach bins in "1" "1 5" "5 1" {
    quietly rdplot y x, covs(z) nbins(`bins') hide genvars precision(double)
    bysort rdplot_id: egen double avg = mean(y)
    assert abs(rdplot_mean_y-avg)<1e-6
    drop avg rdplot_*
}

* The number of bins does not depend on where the scores are or on their units.
gen double far = x + 5000
gen double gap = x + 5000*(x>=0)
gen double big = 1e6*x
foreach b in es esmvpr qs qsmvpr {
    quietly rdplot y x, p(1) binselect(`b') hide
    local bins "`e(J_star_l)' `e(J_star_r)'"
    quietly rdplot y far, c(5000) p(1) binselect(`b') hide
    assert "`e(J_star_l)' `e(J_star_r)'"=="`bins'"
    quietly rdplot y big, p(1) binselect(`b') hide
    assert "`e(J_star_l)' `e(J_star_r)'"=="`bins'"
    * Quantile-spaced bins do not use the distance from the scores to the cutoff.
    if inlist("`b'", "qs", "qsmvpr") {
        quietly rdplot y gap, c(5000) p(1) binselect(`b') hide
        assert "`e(J_star_l)' `e(J_star_r)'"=="`bins'"
    }
}

* The polynomial fit does not depend on the units of the scores either.
quietly rdplot y x, hide genvars
rename rdplot_hat_y fit
drop rdplot_*
assert !missing(fit)
foreach unit in 1e-5 1e5 1e7 {
    gen double scaled = `unit'*x
    quietly rdplot y scaled, hide genvars
    assert reldif(rdplot_hat_y,fit)<1e-7
    drop scaled rdplot_*
}

* With covariates, neither does it when only one side is in large units. The
* weights undo the change in the 1/h of that side.
gen double right = cond(x<0, x, 1e5*x)
gen double wt = cond(x<0, 1, 1e5)
quietly rdplot y x, covs(z) hide genvars
rename rdplot_hat_y fit_z
scalar gamma = el(e(coef_covs),1,1)
drop rdplot_*
quietly rdplot y right, covs(z) weights(wt) hide genvars
assert reldif(rdplot_hat_y,fit_z)<1e-7
assert reldif(el(e(coef_covs),1,1),gamma)<1e-7

* Wider b cannot supply missing degrees of freedom at h.
clear
set obs 20
gen double x = cond(_n<=10,_n-11,_n-10)
gen double y = 1+x+(x>=0)+sin(x)
gen ids = sign(x)*ceil(abs(x)/3)
quietly rdrobust y x, h(2.5) b(7.5) kernel(uniform) vce(hc1)
assert missing(e(se_tau_cl)) & !missing(e(se_tau_rb))
quietly rdrobust y x, h(3.5) b(7.5) kernel(uniform) vce(cr1 ids)
assert missing(e(se_tau_cl)) & !missing(e(se_tau_rb))

display "RDROBUST_REGRESSION_OK"
