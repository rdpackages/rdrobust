* Run from stata/ with Stata 16 after building lrdrobust.mlib.
version 16.0
clear all
set more off
adopath ++ "."
mata: mata mlib index

* Every cluster at the same scores, as in a balanced panel. With G clusters the leverage
* block of each one is I/G, so that with n observations and k coefficients on a side
* cr2 = cr1*sqrt((n-k)/(n-1)) and cr3 = cr2*sqrt(G/(G-1)).
set obs 320
gen long id = ceil(_n/16)
gen double t = _n - 16*(id-1) - 8.5
gen double y = 1 + .1*t + .5*(t>0) + sin(id^2)*(1 + .05*t) + cos(_n^2/3)
foreach T in 5 6 7 8 {
    forvalues p = 0/2 {
        local opts "h(`T') p(`p') kernel(uniform) masspoints(off) nowarnings"
        quietly rdrobust y t, `opts' vce(cr1 id)
        scalar cl = e(se_tau_cl)*sqrt((20*`T'-`p'-1)/(20*`T'-1))
        scalar rb = e(se_tau_rb)*sqrt((20*`T'-`p'-2)/(20*`T'-1))
        forvalues j = 2/3 {
            quietly rdrobust y t, `opts' vce(cr`j' id)
            assert reldif(e(se_tau_cl), cl*sqrt(20/19)^(`j'-2))<1e-9
            assert reldif(e(se_tau_rb), rb*sqrt(20/19)^(`j'-2))<1e-9
        }
    }
}

* Scores in any units, and a covariate with a large mean.
clear
set obs 1000
gen double x = (_n - 500.5)/500
gen double y = 1 + x + .5*(x>=0) + .5*cos(_n^2/3)
gen long g = floor((_n-1)/10)
gen double z = round(sin(_n^2), 2^-20)
replace y = y + .8*z
gen double X = .
gen double Z = z + 1e6
forvalues p = 1/3 {
    foreach vce in "nn" "cr2 g" {
        quietly rdrobust y x, p(`p') vce(`vce') covs(z)
        scalar h  = e(h_l)
        scalar cl = e(tau_cl)
        scalar se = e(se_tau_rb)
        quietly rdbwselect y x, p(`p') vce(`vce') stdvars(off)
        scalar h2 = e(h_mserd)
        foreach s in 1e-10 1e-4 16000 1e6 1e10 {
            quietly replace X = x*`s'
            quietly rdrobust y X, p(`p') vce(`vce') covs(z)
            assert reldif(e(h_l)/`s', h)<1e-6 & reldif(e(tau_cl), cl)<1e-6 & reldif(e(se_tau_rb), se)<1e-6
            quietly rdbwselect y X, p(`p') vce(`vce') stdvars(off)
            assert reldif(e(h_mserd)/`s', h2)<1e-5
        }
        quietly rdrobust y x, p(`p') vce(`vce') covs(Z)
        assert reldif(e(h_l), h)<1e-3 & reldif(e(tau_cl), cl)<1e-3
        quietly rdbwselect y x, p(`p') vce(`vce') covs(Z)
        assert reldif(e(h_mserd), h)<1e-3
    }
}

* Categories by date dummies, as steps and as periods. Many are the same inside h.
foreach seed in 1216 3112 4168 {
    clear
    set seed `seed'
    set obs 600
    gen double x = runiform(-1, 1)
    gen g = ceil(8*runiform())
    gen double y = x + (x>=0) + (g==2) + rnormal()
    forvalues c = 1/8 {
        forvalues j = 1/11 {
            gen byte s`c'_`j' = g==`c' & x < -1.1+.2*`j'
            gen byte p`c'_`j' = g==`c' & ceil(5*(x+1.1))==`j'
        }
    }
    drop s1_11 p1_11
    quietly rdrobust y x, h(.6) covs(s*) nowarnings
    scalar cl = e(tau_cl)
    scalar rb = e(se_tau_rb)
    quietly rdrobust y x, h(.6) covs(p*) nowarnings
    assert reldif(e(tau_cl), cl)<1e-8 & reldif(e(se_tau_rb), rb)<1e-8
}

display "RDROBUST_NUMERICS_OK"
