* Run from stata/ with Stata 16 after building lrdrobust.mlib.
version 16.0
clear all
set more off
adopath ++ "."
mata: mata mlib index

* Covariates in any units, against 60-digit arithmetic. z1, z2 and z3 add up to 1
* on the left, except far from the cutoff.
set obs 1000
gen double x = (_n - 500.5)/500
gen double y = 1 + x + .5*(x>=0) + .5*cos(_n^2/3)
gen byte none = mod(_n,5)==0 & (x>0 | x<-.6)
forvalues j = 1/3 {
    gen double z`j' = mod(_n,3)==`j'-1 & !none
}
gen double z4 = sin(_n^2)
replace y = y + .3*z1 + .5*z2 + .4*z3 + .8*z4

foreach units in "1 1 1 1" "1 1 1 1e8" "1e-8 1 1e4 1" "1e-9 1e-9 1e-9 1e-9" {
    tokenize `units'
    forvalues j = 1/4 {
        gen double Z`j' = z`j'*``j''
    }
    quietly rdrobust y x, covs(Z1-Z4)
    assert reldif(e(h_l), .226690518331)<1e-9
    assert reldif(e(tau_cl), .493946438308)<1e-9 & reldif(e(se_tau_rb), .129892454751)<1e-9
    quietly rdbwselect y x, covs(Z1-Z4)
    assert reldif(e(h_mserd), .226690518331)<1e-9

    * With h = .4 the covariates are not collinear, and covs_drop() makes no difference.
    foreach drop in pinv invsym off {
        quietly rdrobust y x, covs(Z1-Z4) h(.4) covs_drop(`drop')
        assert reldif(e(tau_cl), .453812913627)<1e-9 & reldif(e(se_tau_rb), .119967383943)<1e-9
        quietly rdplot y x, covs(Z1-Z4) covs_drop(`drop') hide
        matrix b = e(coef_l), e(coef_r)
        assert reldif(b[1,1], 1.17845321861)<1e-6 & reldif(b[1,2], 1.57057689214)<1e-6
    }
    drop Z1-Z4
}

display "RDROBUST_COVS_UNITS_OK"
