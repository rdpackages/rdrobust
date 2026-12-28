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
gen long g2 = cond(mod(_n,40)==0, _n, 2000 + (x>0))
gen double X = .

* CR2 and CR3 standard errors from their definitions in 70-digit arithmetic,
* with the leverage of the fit that gives the residuals: order p and h for the
* conventional one, order p+1 and b for the robust one. Any units of x.
* With g2 one cluster per side has leverage 1 in the robust fit.
* vce, cluster, p, h, b, conventional, robust
foreach case in ///
    "cr2 g 0 1.2 1.6 .4159697196040 .7330457932820" ///
    "cr2 g 1 1.2 1.6 .9095837733829 1.1583371194551" ///
    "cr2 g 1 1.6 1.2 .7483738325943 1.5973983348597" ///
    "cr2 g 2 1.6 1.2 1.1722110400180 2.2410174446176" ///
    "cr2 g2 2 1.2 1.2 .3187425880818 .0266097902053" ///
    "cr3 g 0 1.2 1.6 .4461926242673 .8416523754740" ///
    "cr3 g 1 1.2 1.6 1.1094270984158 1.5606092959811" ///
    "cr3 g 1 1.6 1.2 .8620629111141 2.4869174734326" ///
    "cr3 g 2 1.6 1.2 1.5921894746779 4.8947787435300" ///
    "cr3 g2 2 1.2 1.2 2.8402419209175 .1490282680931" {
    tokenize `case'
    foreach s in 1 .001 1000 {
        quietly replace X = x*`s'
        quietly rdrobust y X, h(`=`4'*`s'') b(`=`5'*`s'') p(`3') vce(`1' `2') nowarnings
        assert reldif(e(se_tau_cl), `6')<1e-9 & reldif(e(se_tau_rb), `7')<1e-9
    }
}

* The selectors use the same variances.
quietly rdbwselect y x, p(2) vce(cr3 g) stdvars(off)
scalar h1 = e(h_mserd)
quietly rdbwselect y X, p(2) vce(cr3 g) stdvars(off)
assert reldif(e(h_mserd)/1000, h1)<1e-7

display "RDROBUST_CR2_CR3_OK"
