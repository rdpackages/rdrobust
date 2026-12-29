********************************************************************************
* RDROBUST STATA PACKAGE -- rdrobust_functions
* Authors: Sebastian Calonico, Matias D. Cattaneo, Max H. Farrell, Rocio Titiunik
********************************************************************************
*!version 11.1.3  2026-12-21

version 16.0

capture mata mata drop rdrobust_res()
mata
real matrix rdrobust_res(real matrix X, real matrix y, real matrix T, real matrix Z, real matrix m, real matrix hii, string vce, real scalar matches, dups, dupsid, real scalar d, | real scalar n_df)
{
n = length(y)
if (args()==11) n_df = n
dT=dZ=0
if (rows(T)>1) dT = 1
if (rows(Z)>1) dZ = cols(Z)
res = J(n,1+dT+dZ,.)		
if (vce=="nn") {
	for (pos=1; pos<=n; pos++) {
		rpos = dups[pos] - dupsid[pos]
		lpos = dupsid[pos] - 1
		while (lpos+rpos < min((matches,n-1))) {
			if (pos-lpos-1 <= 0) rpos = rpos + dups[pos+rpos+1]
			else if (pos+rpos+1>n) lpos = lpos + dups[pos-lpos-1]
			else {
				dleft  = X[pos] - X[pos-lpos-1]
				dright = X[pos+rpos+1] - X[pos]
				nn_tol = max((dleft, dright)) * sqrt(epsilon(1))
				if      (dleft - dright >  nn_tol) rpos = rpos + dups[pos+rpos+1]
				else if (dright - dleft >  nn_tol) lpos = lpos + dups[pos-lpos-1]
				else {
					rpos = rpos + dups[pos+rpos+1]
					lpos = lpos + dups[pos-lpos-1]
				}
			}
		}
		ind_J = (pos-lpos)::(pos+rpos)
		y_J   = sum(y[ind_J])-y[pos]
		Ji = length(ind_J)-1
		res[pos,1] = sqrt(Ji/(Ji+1))*(y[pos] :- y_J/Ji)
		if (dT==1) {
				T_J = sum(T[ind_J])-T[pos]
				res[pos,2] = sqrt(Ji/(Ji+1))*(T[pos] :- T_J/Ji)
		}
		if (dZ>0) {
			for (i=1; i<=dZ; i++) {
				Z_J = sum(Z[ind_J,i])-Z[pos,i]
				res[pos,1+dT+i] = sqrt(Ji/(Ji+1))*(Z[pos,i] :- Z_J/Ji)
			}
		}
	}		
}
else if (vce=="hc0" | vce=="hc1" | vce=="hc2" | vce=="hc3") {
 	 if (vce=="hc0") w = 1
	 if (vce=="hc1") w = n_df > d ? sqrt(n_df/(n_df-d)) : .
	 if (vce=="hc2") w = sqrt(1:/(1:-hii))
	 if (vce=="hc3") w =      1:/(1:-hii)
	 res[,1] = w:*(y-m[,1])
	 if (dT==1) res[,2] = w:*(T-m[,2])
	 if (dZ>0) {
		for (i=1; i<=dZ; i++) {
			res[,1+dT+i] = w:*(Z[,i]-m[,1+dT+i])
		}
	}
}
return(res)
}
mata mosave rdrobust_res(), replace
end

*************************************************************************************************************************************************************
capture mata mata drop rdrobust_kweight()
mata
real matrix rdrobust_kweight(real matrix X, real scalar c, real scalar h, string kernel)
{
u = (X:-c)/h
	if (kernel=="epanechnikov" | kernel=="epa") {
		w = (0.75:*(1:-u:^2):*(abs(u):<=1))/h
	}
	else if (kernel=="uniform" | kernel=="uni") {
		w = (0.5:*(abs(u):<=1))/h
	}
	else {
		w = ((1:-abs(u)):*(abs(u):<=1))/h
	}	
return(w)	
}
mata mosave rdrobust_kweight(), replace
end

*************************************************************************************************************************************************************
capture mata mata drop rdrobust_cholinv()
mata
// Inverse of the cross product A. cholinv() returns missing values when the diagonal has
// numbers of very different size, as with powers of scores in large or small units.
// Powers of 16 bring it near 1 here, and add no rounding.
real matrix rdrobust_cholinv(real matrix A)
{
	real colvector s

	s = 16:^(-round(ln(diagonal(A))/ln(256)))
	return(cholinv(s:*A:*s'):*s:*s')
}
mata mosave rdrobust_cholinv(), replace
end

*************************************************************************************************************************************************************
capture mata mata drop rdrobust_covs_net()
capture mata mata drop rdrobust_covs_comb()
capture mata mata drop rdrobust_covs_coef()
mata
// Residuals of the columns of D from the polynomial R, times the square root of the
// weights. The second pass takes out what rounding left in the first.
real matrix rdrobust_covs_net(real matrix D, real matrix R, real colvector W, real matrix invG)
{
	real scalar i
	real matrix E

	E = D
	for (i=1; i<=2; i++) E = E - R*(invG*quadcross(R, W, E))
	return(E:*sqrt(W))
}

// Combinations T of the covariates Z that a fit can use: E*T is orthonormal, where E is
// rdrobust_covs_net() of Z. Each covariate is divided by its size, the root mean square
// of its values other than 0, so that none is left out because of its units. A
// combination is not used if its mean square net of the polynomial is up to 1e-15. With
// collinear covariates rounding leaves far less than that there, but more in Z'WZ net of
// the polynomial.
real matrix rdrobust_covs_comb(real matrix E, real matrix Z, real colvector W)
{
	real rowvector size, l
	real colvector s, k, z
	real matrix A, U, V, Vt

	size = editmissing(sqrt(quadcolsum(W:*Z:^2):/quadcolsum(W:*(Z:!=0))), 1)
	size = size + (size:==0)
	A = E:/size
	if (rows(A)<cols(A)) A = A \ J(cols(A)-rows(A), cols(A), 0)
	svd(A, U, s, Vt)
	// In Stata 16 svd() can return wrong vectors when many of more than 25 columns are
	// collinear. Tested on one vector; where it fails, the eigenvectors V of A'A are used,
	// and A*V is made orthonormal.
	z = sqrt(1::cols(A))
	if (norm((Vt'*(Vt*z) - z) \ (Vt'*(s:^2:*(Vt*z)) - quadcross(A, A*z))/quadsum(W)) > 1e-10*norm(z)) {
		symeigensystem(quadcross(A, A), V=., l=.)
		if (norm(V*(V'*z) - z) > 1e-10*norm(z)) return(J(cols(Z), 1, .))
		l = quadcolsum((A*V):^2)
		k = selectindex(l:>1e-15*quadsum(W))
		if (length(k)==0) return(J(cols(Z), 1, 0))
		V = V[,k]:/sqrt(l[k])
		return((V:/size')*luinv(cholesky(quadcross(A*V, A*V)))')
	}
	k = selectindex(s:^2:>1e-15*quadsum(W))
	return(length(k) ? Vt[k,]':/size':/s[k]' : J(cols(Z), 1, 0))
}

// Coefficients of the covariates Z, where E is rdrobust_covs_net() of the outcome, the
// treatment (if fuzzy) and Z.
real matrix rdrobust_covs_coef(real matrix E, real matrix Z, real colvector W)
{
	real scalar d
	real matrix T

	d = cols(E) - cols(Z)
	T = rdrobust_covs_comb(E[,(d+1)..cols(E)], Z, W)
	return(T*quadcross(E[,(d+1)..cols(E)]*T, E[,1..d]))
}
mata mosave rdrobust_covs_net(), replace
mata mosave rdrobust_covs_comb(), replace
mata mosave rdrobust_covs_coef(), replace
end

*************************************************************************************************************************************************************
capture mata mata drop rdrobust_bw()
mata
real matrix rdrobust_bw(real matrix Y, real matrix X, real matrix T, real matrix Z, real matrix C, real matrix W, real scalar c, real scalar o, real scalar nu, real scalar o_B, real scalar h_V, real scalar h_B, real scalar scale, string vce, real scalar nnmatch, string kernel, dups, dupsid, covs_drop_coll, | string scalar cr_method, transmorphic vcache)
{
	// cr_method: "" | "cr1" | "crv2" | "crv3". Cluster path only.
	// vcache: optional asarray("string") keyed by "o_nu". T1 (2026-05-15):
	// V-fit depends only on (o, nu) at fixed h_V. Callers pass a per-side
	// asarray to share results across the 6-18 pilot calls per rdrobust.
	real scalar has_vcache, used_cache
	string scalar vkey
	real colvector packed
	if (args() < 20) cr_method = ""
	has_vcache = (args() >= 21)
	used_cache = 0
	vkey = sprintf("%g_%g", o, nu)
	dT = dZ = dC = eC = indC = 0
	dW = length(W)
	if (has_vcache) {
		if (asarray_contains(vcache, vkey)) {
			packed = asarray(vcache, vkey)
			V_V    = packed[1]
			BConst = packed[2]
			n_s    = packed[3]
			s      = packed[4..(3 + n_s)]
			if (rows(T)>1) dT = 1
			if (rows(Z)>1) dZ = cols(Z)
			if (rows(C)>1) dC = 1
			used_cache = 1
			if (V_V>=.) return((.,.,.,1/(2*o+3)))
		}
	}
	if (used_cache == 0) {
	w = rdrobust_kweight(X, c, h_V, kernel)
	if (dW>1) {
		w = W:*w
	}
	ind_V = selectindex(w:> 0); eY = Y[ind_V];eX = X[ind_V];eW = w[ind_V]
	n_V = length(ind_V)
	// A pilot with fewer distinct x than coefficients is not identified. The
	// caller reports it; counting values gives the same answer as R and Python.
	if (rows(uniqrows(eX)) < o+1) {
		if (has_vcache) asarray(vcache, vkey, (.,.,1,1))
		return((.,.,.,1/(2*o+3)))
	}
	D_V = eY
	// Q1: Vandermonde via successive multiplication.
	R_V = J(n_V,o+1,1)
	if (o >= 1) {
		u_V_tmp = eX :- c
		for (j=2; j<=(o+1); j++) R_V[.,j] = R_V[.,j-1] :* u_V_tmp
	}
	invG_V = rdrobust_cholinv(quadcross(R_V,eW,R_V))
	if (hasmissing(invG_V)) invG_V = pinv(quadcross(R_V,eW,R_V))
	e_v = J((o+1),1,0); e_v[nu+1]=1
	s = 1
	if (rows(T)>1) {
		dT = 1
		eT = T[ind_V]
		D_V = D_V,eT
	}
	if (rows(Z)>1) {
		dZ = cols(Z)
		colsZ = (2+dT)::(2+dT+dZ-1)
		eZ   = Z[ind_V,]
		D_V  = D_V,eZ
		U    = quadcross(R_V:*eW,D_V)
		ZWD  = quadcross(eZ,eW,D_V)
		UiGU = quadcross(U[,colsZ],invG_V*U) 
		ZWZ  = ZWD[,colsZ] - UiGU[,colsZ] 
		ZWY  = ZWD[,1::1+dT] - UiGU[,1::1+dT] 		
		if (covs_drop_coll==0) gamma = cholinv(ZWZ)*ZWY
		if (covs_drop_coll==1) gamma =  invsym(ZWZ)*ZWY
		if (covs_drop_coll==2) gamma = rdrobust_covs_coef(rdrobust_covs_net(D_V, R_V, eW, invG_V), eZ, eW)
		s = 1 \ -gamma[,1]
	}
	if (rows(C)>1) {
		dC = 1
		eC =  C[ind_V] 
		indC = order(eC,1) 
	}
	beta_V = invG_V*quadcross(R_V:*eW,D_V)	
	if (dZ==0 & dT==1) {	
	    tau_Y = factorial(nu)*beta_V[nu+1,1]
		tau_T = factorial(nu)*beta_V[nu+1,2]
		s = (1/tau_T \ -(tau_Y/tau_T^2))
	}
	if (dZ>0 & dT==1) {	
				s_T = (1 \ -gamma[,2])
                tau_Y = factorial(nu)*s'*  vec((beta_V[nu+1,1],beta_V[nu+1,colsZ]))
				tau_T = factorial(nu)*s_T'*vec((beta_V[nu+1,2],beta_V[nu+1,colsZ]))
				s = (1/tau_T \ -(tau_Y/tau_T^2) \ -(1/tau_T)*gamma[,1] + (tau_Y/tau_T^2)*gamma[,2])
	}	
	dups_V=dupsid_V=predicts_V=0
	if (vce=="nn") {
		dups_V   = dups[ind_V]
		dupsid_V = dupsid[ind_V]
	}
	if (vce=="hc0" | vce=="hc1" | vce=="hc2" | vce=="hc3") {
		predicts_V=R_V*beta_V
		if (vce=="hc2" | vce=="hc3") {
			
			hii = rowsum((R_V*invG_V):*(R_V:*eW))
			
		}
	}	
	res_V = rdrobust_res(eX, eY, eT, eZ, predicts_V, hii, vce, nnmatch, dups_V, dupsid_V, o+1)
	// For CR2/CR3 the hat-matrix adjustment uses R_V * sqrt(W); pass invG_V
	// and sqrtRX_V. For other paths these are unused and can be empty.
	sqrtRX_V = (cr_method=="crv2" | cr_method=="crv3") ? R_V:*sqrt(eW) : J(0,0,.)
	invG_V_c = (cr_method=="crv2" | cr_method=="crv3") ? invG_V : J(0,0,.)
	V_V = (invG_V*rdrobust_vce(dT+dZ, s, R_V:*eW, res_V, eC, indC, invG_V_c, sqrtRX_V, cr_method, 0)*invG_V)[nu+1,nu+1]
	v = quadcross(R_V:*eW,((eX:-c):/h_V):^(o+1))
	Hp = J(o+1, 1, 1)
	for (j=1; j<=(o+1); j++) Hp[j] = h_V^((j-1))
	BConst = (diag(Hp)*(invG_V*v))[nu+1]
	if (has_vcache) {
		packed = (V_V \ BConst \ length(s) \ vec(s))
		asarray(vcache, vkey, packed)
	}
	}

	// An undefined pilot from the previous stage, or a window with fewer
	// distinct x than coefficients: pass it on as missing.
	if (h_B>=. | h_B<=0) return((.,.,.,1/(2*o+3)))
	w = rdrobust_kweight(X, c, h_B, kernel)
	if (dW>1) {
		w = W:*w
	}
	ind = selectindex(w:> 0) 
	n_B = length(ind)
	eY = Y[ind];eX = X[ind];eW = w[ind]
	if (rows(uniqrows(eX)) < o_B+1) return((.,.,.,1/(2*o+3)))
	D_B = eY
	// Q1: Vandermonde via successive multiplication.
	R_B = J(n_B,o_B+1,1)
	if (o_B >= 1) {
		u_B_tmp = eX :- c
		for (j=2; j<=(o_B+1); j++) R_B[.,j] = R_B[.,j-1] :* u_B_tmp
	}
	invG_B = rdrobust_cholinv(quadcross(R_B,eW,R_B))
	if (hasmissing(invG_B)) invG_B = pinv(quadcross(R_B,eW,R_B))
	if (dT==1) {
		eT = T[ind]
		D_B = D_B,eT
	}
	if (dZ>0) {
		eZ = Z[ind,]
		D_B = D_B,eZ
	}
	if (dC==1) {
		eC=C[ind]
		indC = order(eC,1) 
	}	
	beta_B = invG_B*quadcross(R_B:*eW,D_B)	
	BWreg=0
	if (scale>0) {
		e_B = J((o_B+1),1,0); e_B[o+2]=1
		dups_B=dupsid_B=hii=predicts_B=0
		if (vce=="nn") {
			dups_B   = dups[ind]
			dupsid_B = dupsid[ind]
		}
		if (vce=="hc0" | vce=="hc1" | vce=="hc2" | vce=="hc3") {
			predicts_B=R_B*beta_B
			if (vce=="hc2" | vce=="hc3") {
				
				hii = rowsum((R_B*invG_B):*(R_B:*eW))
				
			}
		}	
		res_B = rdrobust_res(eX, eY, eT, eZ, predicts_B, hii, vce, nnmatch, dups_B, dupsid_B,o_B+1)
		sqrtRX_B = (cr_method=="crv2" | cr_method=="crv3") ? R_B:*sqrt(eW) : J(0,0,.)
		invG_B_c = (cr_method=="crv2" | cr_method=="crv3") ? invG_B : J(0,0,.)
		V_B = (invG_B*rdrobust_vce(dT+dZ, s, R_B:*eW, res_B, eC, indC, invG_B_c, sqrtRX_B, cr_method, 0)*invG_B)[o+2,o+2]
		BWreg = 3*BConst^2*V_B
	}
	B =  sqrt(2*(o+1-nu))*BConst*(s'*beta_B[o+2,]')
	V = (2*nu+1)*h_V^(2*nu+1)*V_V
	R = scale*(2*(o+1-nu))*BWreg
	rate = 1/(2*o+3)
	return(V,B,R,rate)	
}
mata mosave rdrobust_bw(), replace
end

****************************************************
capture mata mata drop rdrobust_vce()
mata
real matrix rdrobust_vce(real scalar d, real matrix s, real matrix RX, real matrix res, real matrix C, real matrix ind, real matrix invG, real matrix sqrtRX, string scalar cr_method, real scalar k_override, | real scalar n_df, real scalar g_df)
{
	// k_override: when > 0, overrides the (n-1)/(n-k) df correction's k for
	// CR1. Used when RX is a "score-like" matrix (e.g. Q_q) whose ncol is
	// smaller than the effective number of regressors estimated. Without it,
	// CR1 at h!=b under cluster used k=p+1 from cols(Q_q), inconsistent with
	// the q-regression direct path at h=b which uses k=q+1. Pass 0 to use
	// cols(RX) as before.
	// Compute the meat M of the sandwich estimator. Non-cluster path
	// (length(C)<=1) applies HC weighting via the pre-weighted residuals passed
	// in res; cluster paths implement CR1 (df correction) and, with the inverse
	// Gram matrix invG (k x k) and the design sqrtRX (n x k = R*sqrt(W)), CR2 and
	// CR3. Callers pass empty matrices (J(0,0,.)) when not applicable. cr_method
	// selects the cluster variant.

	real scalar k, n, g, i, l, k_df, w
	real matrix M, C_o, RX_o, res_o, info, RX_g, ri, u_g, sv, score_g

	k = cols(RX)
	M = J(k,k,0)
	n = length(C)

	if (n <= 1) {
		// quadcross omits missing rows. Preserve an undefined HC1 scale
		// for a saturated fit instead of reporting zero variance.
		if (args()>=11) {
			if (n_df<=k & hasmissing(res)) return(J(k,k,.))
		}
		// non-cluster: residuals already carry HC weights (hc0/hc1/hc2/hc3)
		if (d==0){
			SS = res:^2
			M  = quadcross(RX,SS,RX)
		}
		else {
			// T4: Sigma_{i,j} s_i s_j r_i r_j = (Sigma_l s_l r_l)^2
			// One weighted quadcross instead of an (d+1)^2 Mata loop.
			// s is a column vector (from rdrobust.ado: 1 \ -gamma_p[,1]...).
			real colvector r_comb
			r_comb = res * s
			M = quadcross(RX, r_comb :* r_comb, RX)
		}
		return(M)
	}

	// ---- CR2 and CR3 ----
	// In units of sqrt(W) the regression that gave res has design sqrtRX and
	// weights 1, and its scores are sqrtRX too. No df correction.
	if (rows(invG) > 0) {
		return(rdrobust_vce_qq_cluster(sqrtRX, sqrtRX, J(n,1,1), invG, sqrtRX[,1]:*res, C, ind, d, s, cr_method))
	}

	// ---- cluster path ----
	C_o   = C[ind]
	RX_o  = RX[ind,]
	res_o = res[ind,]
	info  = panelsetup(C_o,1)
	g     = rows(info)

	// ---- Default cluster path (CR1 with finite-sample df correction) ----
	// k_df: which k enters the (n-1)/(n-k) correction. Defaults to cols(RX)
	// unless caller passes a positive k_override.
	// The conventional score array can contain rows used only for bias
	// correction. Use counts at h without dropping rows from the score loop.
	if (args()<11) n_df = n
	if (args()<12) g_df = g
	k_df = k_override > 0 ? k_override : k
	if (n_df <= k_df | g_df <= 1) return(J(k,k,.))
	w = ((n_df-1)/(n_df-k_df)) * (g_df/(g_df-1))
	if (d==0){
		for (i=1; i<=g; i++) {
			RX_g = panelsubmatrix(RX_o, i, info)
			ri   = panelsubmatrix(res_o, i, info)
			u_g  = quadcross(RX_g, ri)'
			M = M + quadcross(u_g, u_g)
		}
	}
	else {
		for (i=1; i<=g; i++) {
			RX_g = panelsubmatrix(RX_o, i, info)
			ri   = panelsubmatrix(res_o, i, info)
			sv   = J(1+d, k, .)
			for (l=1; l<=1+d; l++) {
				sv[l,] = quadcross(RX_g, s[l]:*ri[,l])'
			}
			score_g = colsum(sv)
			M = M + quadcross(score_g, score_g)
		}
	}
	return(w*M)
}
mata mosave rdrobust_vce(), replace
end

capture mata mata drop rdrobust_vce_qq_cluster()
mata
real matrix rdrobust_vce_qq_cluster(
    real matrix Q, real matrix R_q, real colvector W_b, real matrix invG_q,
    real matrix res, real matrix C, real matrix ind,
    real scalar d, real matrix s, string scalar cr_method)
{
    // Meat M of the CR2 and CR3 cluster-robust variance, V = invG_p * M * invG_p.
    //
    // Q holds the scores of the estimate (Q_q for the bias-corrected one), res the
    // residuals of the regression on R_q with weights W_b and inverse Gram matrix
    // invG_q. The leverage is that of this regression, the matrix analog of hii in
    // HC2/HC3: with H_gg = R_g invG_q R_g' W_g, the score of cluster g is
    //   CR2 (Bell & McCaffrey 2002):       Q_g' (I - H_gg)^(-1/2) e_g
    //   CR3 (Pustejovsky & Tipton 2018):   Q_g' (I - H_gg)^(-1)   e_g
    // ind sorts the rows by cluster, as panelsetup() needs.

    real scalar i, j
    real matrix M, K, B, V, info, Q_o, B_o, B_g, A_g, Vt
    real colvector e, W_o, W_g, e_g, f, score, sv, z
    real rowvector l

    // B'W_bB = I, so H_gg = B_g B_g' W_g in any units of x. B and e get a second
    // step each: a leverage close to 1 would multiply their rounding error.
    K = cholesky(invG_q)
    if (hasmissing(K)) {                // pinv() of a pilot fit
        symeigensystem(invG_q, V=., l=.)
        K = V :* sqrt(l :* (l :> 0))
    }
    B = R_q * K
    B = B * (1.5*I(cols(B)) - 0.5*quadcross(B, W_b, B))
    e = res[,1..(1+d)] * s
    e = e - B * quadcross(B, W_b, e)
    M = J(cols(Q), cols(Q), 0)
    if (hasmissing(e)) return(J(cols(Q), cols(Q), .))  // quadcross() would skip these rows

    Q_o  = Q[ind,]
    B_o  = B[ind,]
    W_o  = W_b[ind]
    e    = e[ind]
    info = panelsetup(C[ind], 1)
    z    = sqrt(1::cols(B))
    for (i = 1; i <= rows(info); i++) {
        B_g = panelsubmatrix(B_o, i, info)
        W_g = panelsubmatrix(W_o, i, info)
        e_g = panelsubmatrix(e,   i, info)
        // l: eigenvalues of I - B_g' W_g B_g. If one is 0, the regression has no
        // solution without cluster g. Then e_g is 0 in that direction and takes no
        // adjustment (generalized inverse).
        A_g = quadcross(B_g, W_g, B_g)
        symeigensystem(A_g, V=., l=.)
        // In Stata 16 this can return missing values with no error, for example when all
        // clusters have the same scores, and quadcross() below would skip the cluster.
        // Tested on one vector; svd() gives the same, as no eigenvalue is negative.
        if (norm((V*(V'*z) - z) \ (V*(l':*(V'*z)) - A_g*z)) > 1e-10) {
            svd(A_g, V=., sv=., Vt=.)
            if (hasmissing(sv)) return(J(cols(Q), cols(Q), .))
            l = sv'
        }
        l = 1 :- l
        f = J(cols(l), 1, 0)
        for (j = 1; j <= cols(l); j++) {
            if (l[j] > 1e-10) f[j] = 1 / (cr_method == "crv2" ? l[j] + sqrt(l[j]) : l[j])
        }
        e_g   = e_g + B_g * (V * (f :* (V' * quadcross(B_g, W_g, e_g))))
        score = quadcross(panelsubmatrix(Q_o, i, info), e_g)
        M     = M + score * score'
    }

    return(M)
}
mata mosave rdrobust_vce_qq_cluster(), replace
end


capture mata mata drop rdrobust_groupid()
mata
real colvector rdrobust_groupid(real colvector x, real vector at)
{
        real scalar i, j
        real colvector result, p
        result = J(rows(x),1,.)
        j = length(at)
		
        for (i=rows(x); i>0; i--) {
                        if (x[i]>=.) continue
         
			for (; j>0; j--) {
				if (at[j]<=x[i]) break
			}
            if (j>0) result[i,1] = j
        }
		
        return(result)
}
mata mosave rdrobust_groupid(), replace 
end


capture mata mata drop rdrobust_median()
mata
real colvector rdrobust_median(real colvector x)
{	
  n = length(x)
  s = sort(x,1)
  if (mod(n,2)==1) {  	
	result = s[(n+1)/2]
  } 
  else{
    i = n/2
    med1 = s[i]
    med2 = s[i+1]
    result = (med1+med2)/2	
  }     
	return(result)  
}
mata mosave rdrobust_median(), replace 
end


capture mata mata drop rdrobust_collapse()
mata
real matrix rdrobust_collapse(real matrix x, real colvector id)
{	
	info  = panelsetup(id,1)
	g     = rows(info)
	mean = J(g,2,.)
	var  = J(g,1,.)
	
	for (i=1; i<=g; i++) {
			Xi       = panelsubmatrix(x,  i, info)
			mean[i,] = mean(Xi)
			var[i]   = variance(Xi[,2])
	}
		
		nobs =  (info[,2]-info[,1]) :+ 1
		result = nobs, mean, var	
		return(result)  		
}	
mata mosave rdrobust_collapse(), replace 
end

********************************************************************************
* Build the distribution Mata library.  The individual .mo files above are kept
* useful for development, but rdrobust.pkg ships lrdrobust.mlib.
********************************************************************************
mata: mata mlib create lrdrobust, replace
mata: mata mlib add lrdrobust rdrobust_res() rdrobust_kweight() rdrobust_cholinv() rdrobust_covs_net() rdrobust_covs_comb() rdrobust_covs_coef() rdrobust_bw() rdrobust_vce() rdrobust_vce_qq_cluster() rdrobust_groupid() rdrobust_median() rdrobust_collapse()
mata: mata mlib index
