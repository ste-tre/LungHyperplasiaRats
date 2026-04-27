#-------------------------------------------------------------------------------
# CEA Likelihood functions for hyperplasia with analytic integration
# stochastic detection with 3 parameters (ie fixed percentage for size classes) 
# and stochastic detection with 1 parameter (to fit like in Little et al)
# ST ottobre 2024
#---------------------------------------------------------------------------------

# reference values for number of cells in 1 mm hyperplasia: 100

yref <- 100
y0 <- 0

#-----------------------------------------------------------------------------
# Function to compute the number of cells for given size in mm, default 2D model
compute_cells <- function(yref ,size, dim = 2 ){
	# give size in mm!
	# standard is 2D model
	# yref is number of cells in hyperplasia of 1 mm diameter for 3d model
	y <- yref *(size)^dim # divide formula in mm
	return(y)
}

#---------------------------------------------------------------
# Compute expected number of hyperplasia at given time t 
#---------------------------------------------------------------
# E[N(t)] = Prob[D(t) > 0] = 1 - Prob[D(t) = 0]
#	    = (1-Psi(1,0, t, s))/p_infty

# Need to consider three cases depending on the relative position 
# of the origin time s of clone (on which then we integrate) and 
# time of detection: in same interval, in two adjacent intervals,
# or s in the first and t in the last interval 


#----------------------------------------------------------------
# One interval: time of origin of tumor s and t are in the same interval 
# (before, during or after exposure => use parameters accordingly)

compute_function_E1 <- function(t, t0, A0, B0, alpha, Nnu0 ) {
	
	# s is in the same interval t0-t as t (t0 can be tb or te, too), 
	# A0, B0 are the solutions of the quadratic equation associated to the PDE 
	# Nnu0 and alpha are usual bio par

	coef <- Nnu0
	A <- A0-1
	B <- 1-A0
	C <- A0-1
	D <- 1-B0

	#Analytic integration
	retval1 <- ((B*C-A*D)*log(C + D) + B*C*alpha*(A0-B0)*t)/(C*D*alpha*(A0-B0))
	retval2 <- ((B*C-A*D)*log(C*exp(alpha*(A0-B0)*(t-t0)) + D) + B*C*alpha*(A0-B0)*t0)/(C*D*alpha*(A0-B0))

	retval <- coef*(retval1 - retval2) 
	return(retval)

}

#----------------------------------------------------------------------------
# Two intervals: time of origin s and t are in two consecutive intervals
# (before & during or during & after exposure => use parameters accordingly)

compute_function_E2 <- function(t, t1, t0, A0, B0, A1, B1, alpha1, Nnu0, alpha0){

	# s is in interval t0-t1, A0, B0, Nnu0 are the solutions of the quadratic eq in the interval of s
	# A1, B1, alpha1 are the solutions in the interval of t

	
	to_integrate <- function(t, s, t1, A0, B0, A1, B1, alpha1, Nnu0, alpha0) {
		coef <- Nnu0
		F1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-B1)*B0 + (B1-B0)*A0
		G1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-A1)*B0 + (A1-B0)*A0
		H1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-B1) + (B1-B0)
		K1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-A1) + (A1-B0)

		num <- exp(alpha1*(A1-B1)*(t-t1))*(1-A1)*(H1-F1)*H1 + (B1-1)*(K1-G1)*H1
		den <- exp(alpha1*(A1-B1)*(t-t1))*(1-A1)*(H1-F1)*H1 + (B1-1)*(H1-F1)*K1
		return(coef*(num/den))

	}
	
	# Numeric integration on the time of origin s
	retval <- apply(cbind(t, t1, t0, A0, B0, A1, B1, alpha1, Nnu0, alpha0), 1, 
				function(x) integrate(to_integrate, x[3], x[2], 
					t = x[1], t1 = x[2], A0 = x[4], B0 = x[5], A1 = x[6], B1 = x[7], alpha1 = x[8], Nnu0 =x[9], alpha0 = x[10] )$value)

	return(retval)
	
}

#---------------------------------------------------------------------------------
# Three intervals: time of origin s is in the first interval, ie before exposure
# and t is third interval, ie after exposure, 
# before and after exposure have same bio parameters

compute_function_E3 <- function(t, t1, t2, A0, B0, A1, B1, alpha0, alpha1, Nnu0){

	# s is in interval 0-t1 and t in interval t2-infinity
	# A0, B0, alpha0, Nnu0 are the solutions for both the intervals of s and t (before and after exposure)
	# A1, B1, alpha1, for the interval inbetween (during exposure)

	
	to_integrate <- function(t, s, t1, t2, A0, B0, A1, B1, alpha0, alpha1, Nnu0) {
		coef <- Nnu0
		F1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-B1)*B0 + (B1-B0)*A0
		G1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-A1)*B0 + (A1-B0)*A0
		H1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-B1) + (B1-B0)
		K1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-A1) + (A1-B0)

		F2 <- exp(alpha1*(A1-B1)*(t2-t1))*(A1-B0)*F1 + (B0-B1)*G1
		G2 <- exp(alpha1*(A1-B1)*(t2-t1))*(A1-A0)*F1 + (A0-B1)*G1
		H2 <- exp(alpha1*(A1-B1)*(t2-t1))*(A1-B0)*H1 + (B0-B1)*K1
		K2 <- exp(alpha1*(A1-B1)*(t2-t1))*(A1-A0)*H1 + (A0-B1)*K1

		num <- exp(alpha0*(A0-B0)*(t-t2))*(1-A0)*(H2-F2)*H2 + (B0-1)*(K2-G2)*H2
		den <- exp(alpha0*(A0-B0)*(t-t2))*(1-A0)*(H2-F2)*H2 + (B0-1)*(H2-F2)*K2

		return(coef*(num/den))

	}
	
	# Numeric integration on the time of origin s

	retval <- apply(cbind(t, t1, t2, A0, B0, A1, B1, alpha0, alpha1, Nnu0), 1, 
					function(x) integrate(to_integrate, 0, x[2], 
						t = x[1],t1 = x[2], t2 = x[3], A0 = x[4], B0 = x[5], A1 = x[6], B1 = x[7], alpha0 = x[8], alpha1 = x[9], Nnu0 =x[10] )$value)
	
	return(retval)

}





#---------------------------------------------------------------
# Expected number of hyperplasia: mu = hyperplasia detection rate, 
# if mu = 0 we get deterministic detection 
# time.matrix is supposed to be in msce format, that is 
# [0, 0, t] if death before exposure or no exposure
# [0, tb, t] if death during exposure
# [tb, te, t] if death after exposure
# expInd is boolean vector to identify the interval in which exposure takes place, ie
# [0, 0, 0] if death before exposure
# [0, 0, 1] if death during exposure
# [0, 1, 0] if death after exposure

# Biological parameters are as in TSCE model + detection parameter

# number of detected hyperplasia with stochastic detection with one parameter
# In this case E[N(t)] = Prob[D(t) >0] = 1 - Prob[D(t) = 0] 

#----------------------------------------------------------------------

compute_number_stochastic <- function(par, mu, time.matrix, drate, expInd) {

	# distinguish three cases death before, during or after exposure: booleans 
	during <- which(time.matrix[, 1] == 0 & time.matrix[ ,2] != 0)
	after <- which(time.matrix[, 1] != 0)

	nRats <- dim(time.matrix)[1]
	nTimesteps <- 3

	# prepare parameters 
	X0 <- exp(par[1])
  	Y1 <-  par[2]
  	Y2 <- par[3]
  	gam0 <- par[4]
  	gam1 <- par[5]
  	gam2 <- par[6]
	alpha0 <- par[7]

	alpha <- matrix(alpha0, nrow = nRats, ncol = nTimesteps)
	Nnu0 <- matrix(X0,nrow= nRats,ncol= nTimesteps) + X0*Y1*drate*exp(-Y2*drate)*expInd # initiation
	gamma <- matrix(gam0,nrow= nRats,ncol= nTimesteps) + gam2*(1-exp(-gam1/gam2*drate))*expInd # Net growth 
  	beta <- alpha - gamma

	# solutions of the quadratic eq associated to the PDE 
	As <- (alpha + beta + mu + sqrt((alpha + beta + mu)^2 - 4*alpha*beta))/(2*alpha)
	Bs <- (alpha + beta + mu - sqrt((alpha + beta + mu)^2 - 4*alpha*beta))/(2*alpha)

	# Now add the three cases
	# integral over s for s in the same interval as t, ie last two columns of the time.matrix (if no exposure then s is between 0 and t)
	E1 <- compute_function_E1(t = time.matrix[ ,3], t0 = time.matrix[ , 2], A0 = As[ ,3], B0 = Bs[ , 3], alpha = alpha[ , 3], Nnu0 = Nnu0[, 3] ) 

	# integral for s in the interval before t: this is relevant only for death during or after exposure, otherwise is 0
	E2 <- numeric(length = nRats)
	#E2[during] <- compute_function_E2(t = time.matrix[ during ,3], t1 = time.matrix[during ,2], t0 = time.matrix[during ,1], A0 = As[ during ,2], B0 = Bs[ during ,2], A1 = As[ during,3], B1 = Bs[ during,3], alpha1 = alpha[ during,3], Nnu0 = Nnu0[during, 2])

	#
	E2[after] <- compute_function_E2(t = time.matrix[after ,3], t1 = time.matrix[after ,2], t0 = time.matrix[after ,1], A0 = As[after ,2], B0 = Bs[after ,2], A1 = As[after,3], B1 = Bs[after,3], alpha1 = alpha[after,3],  Nnu0 = Nnu0[after, 2], alpha0 = alpha[after, 2])


	# integral for s before exposure and t after exposure: only relvant for death after exposure
	E3 <- numeric(length = nRats)
	E3[after] <- compute_function_E3(t = time.matrix[after,3], t1 = time.matrix[after,1], t2 = time.matrix[after,2], A0 = As[after,3], B0 = Bs[after,3], 
						   A1 = As[after, 2], B1 = Bs[after,2], alpha0 = alpha[after,3], alpha1 = alpha[after, 2], Nnu0 = Nnu0[after, 1])

	EN <- E1 + E2 + E3
	return(EN)
}





#------------------------------------------------------------
# Probability of having y cells conditioned on detection
#------------------------------------------------------------
# The probability of an hyperplasia having y TICs conditioned on detection
# is P[Y(t) = y | D(t) > 0] = P[Y(t) = y & D(t) > 0]/P[ D(t) > 0]
# the denominator is given by the function compute_number_stochastic 
# (which however cancels out in the formula for the likelihood, so we leave it)
# the numerator is given by the difference
# P[Y(t) = y & D(t) > 0] = P[Y(t) = y] - P[Y(t) = y & D(t) = 0]
# the first term is the uncoditioned probability, ie with detection rate mu = 0, 
# as explained in appendix, the second term has to be computed with mu > 0
#--------------------------------------------------------------
# Again distinguish between there cases depending on the relative position 
# of the time of origin of the clone s and the time of detection t
#--------------------------------------------------------------

# One interval: time of origin of tumor s and t are in the same interval 
# (before, during or after exposure => use parameters accordingly)

compute_function_Py1 <- function(t, t0, A, B, alpha, Nnu0, n ) {
	
	# s is in interval t0-t, 
	# A, B are the solutions of the quadratic equation associated to the PDE 
	# Nnu0 and alpha are usual bio par
	# n is the number of cells

	to_integrate <- function(t, s, t0, A, B, alpha, Nnu0, n) {
		coef <- Nnu0
		a <- exp(alpha*(A-B)*(t-s))*B - A
		b <- B*A - A*B*exp(alpha*(A-B)*(t-s))
		c <- exp(alpha*(A-B)*(t-s)) -1
		d <- B-A*exp(alpha*(A-B)*(t-s))

		coef <- coef*(a*d-b*c)/(d^2)
		retval <- (-c/d)^(n-1)
		return(coef*retval)
	}
	retval <-  apply(cbind(t, t0, A, B, alpha, Nnu0, n), 1, function(x) integrate(to_integrate, x[2], x[1], t = x[1], A = x[3], B = x[4], alpha = x[5], Nnu0 =x[6], n = x[7] )$value)
	return(retval)
}



#----------------------------------------------------------------------------
# Two intervals: time of origin s and t are in two consecutive intervals
# (before & during or during & after exposure => use parameters accordingly)

compute_function_Py2 <- function(t, t1, t0, A0, B0, A1, B1, alpha1, alpha0, Nnu0, n){

	# s is in interval t0-t1, A0, B0, Nnu0 are the solutions of the quadratic eq in the interval of s
	# A1, B1, alpha1 are the solutions in the interval of t

	to_integrate <- function(t, s, t1, A0, B0, A1, B1, alpha1, alpha0, Nnu0, n) {
		coef <- Nnu0
		F1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-B1)*B0 + (B1-B0)*A0
		G1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-A1)*B0 + (A1-B0)*A0
		H1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-B1) + (B1-B0)
		K1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-A1) + (A1-B0)


		a <- exp(alpha1*(A1-B1)*(t-t1))*F1 - G1
		b <- B1*G1 - A1*F1*exp(alpha1*(A1-B1)*(t-t1))
		c <- exp(alpha1*(A1-B1)*(t-t1))*H1 - K1
		d <- B1*K1-A1*H1*exp(alpha1*(A1-B1)*(t-t1))

		coef <- coef*(a*d-b*c)/(d^2)
		retval <- (-c/d)^(n-1)
		return(coef*retval)
	}
	retval <-  apply(cbind(t, t1, t0, A0, B0, A1, B1, alpha1, alpha0, Nnu0, n), 1, 
				function(x) integrate(to_integrate, x[3], x[2], t = x[1], t1 = x[2], A0 = x[4], B0 = x[5], A1 = x[6], B1 = x[7], alpha1 = x[8], alpha0 = x[9], Nnu0 =x[10], n = x[11] )$value)


	return(retval)
}

#---------------------------------------------------------------------------------
# Three intervals: time of origin s is in the first interval, ie before exposure
# and t is third interval, ie after exposure, 
# before and after exposure have same bio parameters

compute_function_Py3 <- function(t, t1, t2, A0, B0, A1, B1, alpha0, alpha1, Nnu0, n){

	# s is in interval 0-t1 and t in interval t2-infinity
	# A0, B0, alpha0, Nnu0 are the solutions for both the intervals of s and t (before and after exposure)
	# A1, B1, alpha1, for the interval inbetween (during exposure)



	to_integrate <- function(t, s, t1, t2, A0, B0, A1, B1, alpha0, alpha1, Nnu0, n) {

		coef <- Nnu0

		F1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-B1)*B0 + (B1-B0)*A0
		G1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-A1)*B0 + (A1-B0)*A0
		H1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-B1) + (B1-B0)
		K1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-A1) + (A1-B0)

		F2 <- exp(alpha1*(A1-B1)*(t2-t1))*(A1-B0)*F1 + (B0-B1)*G1
		G2 <- exp(alpha1*(A1-B1)*(t2-t1))*(A1-A0)*F1 + (A0-B1)*G1
		H2 <- exp(alpha1*(A1-B1)*(t2-t1))*(A1-B0)*H1 + (B0-B1)*K1
		K2 <- exp(alpha1*(A1-B1)*(t2-t1))*(A1-A0)*H1 + (A0-B1)*K1



		a <- exp(alpha0*(A0-B0)*(t-t2))*F2 - G2
		b <- B0*G2 - A0*F2*exp(alpha0*(A0-B0)*(t-t2))
		c <- exp(alpha0*(A0-B0)*(t-t2))*H2 - K2
		d <- B0*K2-A0*H2*exp(alpha0*(A0-B0)*(t-t2))

		coef <- coef*(a*d-b*c)/(d^2)
		retval <- (-c/d)^(n-1)
		return(coef*retval)
	}
	retval <-  apply(cbind(t, t1, t2, A0, B0, A1, B1, alpha0, alpha1, Nnu0, n), 1, function(x) integrate(to_integrate, 0, x[2], t = x[1], t1 = x[2], t2 = x[3], A0 = x[4], B0 = x[5], A1 = x[6], B1 = x[7], alpha0 = x[8], alpha1 = x[9], Nnu0 =x[10], n = x[11] )$value)


	return(retval)

}



#---------------------------------------------------------------
# time.matrix is supposed to be in msce format, that is 
# [0, 0, t] if death before exposure
# [0, tb, t] if death during exposure
# [tb, te, t] if death after exposure
# expInd is boolen vector to identify the interval in which exposure takes place, ie
# [0, 0, 0] if death before exposure
# [0, 0, 1] if death during exposure
# [0, 1, 0] if death after exposure


# already vectorial

compute_Py <- function(par, mu, time.matrix, drate, expInd, n) {

	# distinguish three cases death before, during or after exposure: booleans 
	#during <- which(time.matrix[, 1] == 0 & time.matrix[ ,2] != 0)
	after <- which(time.matrix[, 1] != 0)

	nRats <- dim(time.matrix)[1]
	nTimesteps <- 3

	# prepare parameters 
	X0 <- exp(par[1])
  	Y1 <-  par[2]#exp(par[2])
  	Y2 <- par[3]
  	gam0 <- par[4]
  	gam1 <- par[5]
  	gam2 <- par[6]
	alpha0 <- par[7]

	alpha <- matrix(alpha0, nrow = nRats, ncol = nTimesteps)
	Nnu0 <- matrix(X0,nrow= nRats,ncol= nTimesteps) + X0*Y1*drate*exp(-Y2*drate)*expInd  # initiation
	gamma <- matrix(gam0,nrow= nRats,ncol= nTimesteps) + gam2*(1-exp(-gam1/gam2*drate))*expInd # Net growth 
  	beta <- alpha - gamma 

	# solutions of the quadratic eq associated to the PDE 
	As <- (alpha + beta + mu + sqrt((alpha + beta + mu)^2 - 4*alpha*beta))/(2*alpha)
	Bs <- (alpha + beta + mu - sqrt((alpha + beta + mu)^2 - 4*alpha*beta))/(2*alpha)

	# Now add the three cases
	# integral over s for s in the same interval as t, ie last two columns of the time.matrix
	P1 <- compute_function_Py1(t = time.matrix[ ,3], t0 = time.matrix[ , 2], A = As[ ,3], B = Bs[ , 3], alpha = alpha[ , 3], Nnu0 = Nnu0[, 3], n) 

	# integral for s in the interval before t: this is relevant only for death during or after exposure, otherwise is 0
	P2 <- numeric(length = nRats)
	#P2[during] <- compute_function_Py2(t = time.matrix[ during ,3], t1 = time.matrix[during ,2], t0 = time.matrix[during ,1], 
	#						A0 = As[ during ,2], B0 = Bs[ during ,2], A1 = As[ during,3], B1 = Bs[ during,3], alpha1 = alpha[ during,3], Nnu0 = Nnu0[during, 2], n[during])

	P2[after] <- compute_function_Py2(t = time.matrix[after ,3], t1 = time.matrix[after ,2], t0 = time.matrix[after ,1], 
							A0 = As[after ,2], B0 = Bs[after ,2], A1 = As[after,3], B1 = Bs[after,3], alpha1 = alpha[after,3], alpha0 = alpha[after,2], Nnu0 = Nnu0[after, 2], n[after])


	# integral for s before exposure and t after exposure: only relvant for death after exposure
	P3 <- numeric(length = nRats)
	P3[after] <- compute_function_Py3(t = time.matrix[after,3], t1 = time.matrix[after,1], t2 = time.matrix[after,2], A0 = As[after,3], B0 = Bs[after,3], 
						   A1 = As[after, 2], B1 = Bs[after,2], alpha0 = alpha[after,3], alpha1 = alpha[after, 2], Nnu0 = Nnu0[after, 1], n[after])

	Py <- P1 + P2 + P3
	return(Py)
}



# The probability of the hyperplasia having size y AND being the detected 
# is the difference between unconditional probability and probability of size with no detection


compute_Py_stochastic <- function(par, mu, time.matrix, drate, expInd, n){

Py_0 <- compute_Py(par, mu = 0, time.matrix, drate, expInd, n)
Py_mu <- compute_Py(par, mu = mu, time.matrix, drate, expInd, n)

return(Py_0 - Py_mu)
}


#-----------------------------------------------------------------
# Probability of size in an interval (ylow, yhigh] AND detection
#-----------------------------------------------------------------
# the probability of number of TICs in an interval (ylow, yhigh]
# with detection is given by the difference 
# P[ylow < C(t) <= yhigh & D(t) > 0] = P[C(t) <= yhigh & D(t) > 0] - P[C(t) <= ylow & D(t) > 0]

# Again we need to subtract from the unconditioned probability the probability without detection

# Again distinguish between three cases depending on relative position of s and t
#---------------------------------------------------------------

# One interval: time of origin of tumor s and t are in the same interval 
# (before, during or after exposure => use parameters accordingly)

compute_function_Pi1 <- function(t, t0, A, B, alpha, Nnu0, n ) {
	
	# s is in interval t0-t, 
	# A, B are the solutions of the quadratic equation associated to the PDE 
	# Nnu0 and alpha are usual bio par
	# n is the number of cells

	to_integrate <- function(t, s, t0, A, B, alpha, Nnu0, n) {
		coef <- Nnu0
		a <- exp(alpha*(A-B)*(t-s))*B - A
		b <- B*A - A*B*exp(alpha*(A-B)*(t-s))
		c <- exp(alpha*(A-B)*(t-s)) -1
		d <- B-A*exp(alpha*(A-B)*(t-s))

		coef <- coef*(a*d-b*c)/(d*c + d^2)

		retval <- (1- (-c/d)^n)
		return(coef*retval)
	}
	retval <-  apply(cbind(t, t0, A, B, alpha, Nnu0, n), 1, function(x) integrate(to_integrate, x[2], x[1], t = x[1], A = x[3], B = x[4], alpha = x[5], Nnu0 =x[6], n = x[7] )$value)
	return(retval)
}



#----------------------------------------------------------------------------
# Two intervals: time of origin s and t are in two consecutive intervals
# (before & during or during & after exposure => use parameters accordingly)

compute_function_Pi2 <- function(t, t1, t0, A0, B0, A1, B1, alpha1, alpha0, Nnu0, n){

	# s is in interval t0-t1, A0, B0, Nnu0 are the solutions of the quadratic eq in the interval of s
	# A1, B1, alpha1 are the solutions in the interval of t

	to_integrate <- function(t, s, t1, A0, B0, A1, B1, alpha1, alpha0, Nnu0, n) {
		coef <- Nnu0
		F1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-B1)*B0 + (B1-B0)*A0
		G1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-A1)*B0 + (A1-B0)*A0
		H1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-B1) + (B1-B0)
		K1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-A1) + (A1-B0)


		a <- exp(alpha1*(A1-B1)*(t-t1))*F1 - G1
		b <- B1*G1 - A1*F1*exp(alpha1*(A1-B1)*(t-t1))
		c <- exp(alpha1*(A1-B1)*(t-t1))*H1 - K1
		d <- B1*K1-A1*H1*exp(alpha1*(A1-B1)*(t-t1))

		coef <- coef*(a*d-b*c)/(d*c + d^2)

		retval <- (1- (-c/d)^n)
		return(coef*retval)
	}
	retval <-  apply(cbind(t, t1, t0, A0, B0, A1, B1, alpha1, alpha0, Nnu0, n), 1, 
				function(x) integrate(to_integrate, x[3], x[2], t = x[1], t1 = x[2], A0 = x[4], B0 = x[5], A1 = x[6], B1 = x[7], alpha1 = x[8], alpha0 = x[9], Nnu0 =x[10], n = x[11] )$value)


	return(retval)
}

#---------------------------------------------------------------------------------
# Three intervals: time of origin s is in the first interval, ie before exposure
# and t is third interval, ie after exposure, 
# before and after exposure have same bio parameters

compute_function_Pi3 <- function(t, t1, t2, A0, B0, A1, B1, alpha0, alpha1, Nnu0, n){

	# s is in interval 0-t1 and t in interval t2-infinity
	# A0, B0, alpha0, Nnu0 are the solutions for both the intervals of s and t (before and after exposure)
	# A1, B1, alpha1, for the interval inbetween (during exposure)



	to_integrate <- function(t, s, t1, t2, A0, B0, A1, B1, alpha0, alpha1, Nnu0, n) {

		coef <- Nnu0

		F1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-B1)*B0 + (B1-B0)*A0
		G1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-A1)*B0 + (A1-B0)*A0
		H1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-B1) + (B1-B0)
		K1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-A1) + (A1-B0)

		F2 <- exp(alpha1*(A1-B1)*(t2-t1))*(A1-B0)*F1 + (B0-B1)*G1
		G2 <- exp(alpha1*(A1-B1)*(t2-t1))*(A1-A0)*F1 + (A0-B1)*G1
		H2 <- exp(alpha1*(A1-B1)*(t2-t1))*(A1-B0)*H1 + (B0-B1)*K1
		K2 <- exp(alpha1*(A1-B1)*(t2-t1))*(A1-A0)*H1 + (A0-B1)*K1



		a <- exp(alpha0*(A0-B0)*(t-t2))*F2 - G2
		b <- B0*G2 - A0*F2*exp(alpha0*(A0-B0)*(t-t2))
		c <- exp(alpha0*(A0-B0)*(t-t2))*H2 - K2
		d <- B0*K2-A0*H2*exp(alpha0*(A0-B0)*(t-t2))

		coef <- coef*(a*d-b*c)/(d*c + d^2)

		retval <- (1- (-c/d)^n)
		return(coef*retval)
	}
	retval <-  apply(cbind(t, t1, t2, A0, B0, A1, B1, alpha0, alpha1, Nnu0, n), 1, function(x) integrate(to_integrate, 0, x[2], t = x[1], t1 = x[2], t2 = x[3], A0 = x[4], B0 = x[5], A1 = x[6], B1 = x[7], alpha0 = x[8], alpha1 = x[9], Nnu0 =x[10], n = x[11] )$value)


	return(retval)

}




#---------------------------------------------------------------
# time.matrix is supposed to be in msce format, that is 
# [0, 0, t] if death before exposure
# [0, tb, t] if death during exposure
# [tb, te, t] if death after exposure
# expInd is boolen vector to identify the interval in which exposure takes place, ie
# [0, 0, 0] if death before exposure
# [0, 0, 1] if death during exposure
# [0, 1, 0] if death after exposure


# already vectorial

compute_Pi <- function(par, mu, time.matrix, drate, expInd, nlow, nhigh) {

	# distinguish three cases death before, during or after exposure: booleans 

	nRats <- dim(time.matrix)[1]
	nTimesteps <- 3

	# prepare parameters 
	X0 <- exp(par[1])
  	Y1 <-  par[2]#exp(par[2])
  	Y2 <- par[3]
  	gam0 <- par[4]
  	gam1 <- par[5]
  	gam2 <- par[6]
	alpha0 <- par[7]

	alpha <- matrix(alpha0, nrow = nRats, ncol = nTimesteps)
	Nnu0 <- matrix(X0,nrow= nRats,ncol= nTimesteps) + X0*Y1*drate*exp(-Y2*drate)*expInd  # initiation
	gamma <- matrix(gam0,nrow= nRats,ncol= nTimesteps) + gam2*(1-exp(-gam1/gam2*drate))*expInd # Net growth 
  	beta <- alpha - gamma 

	# solutions of the quadratic eq associated to the PDE 
	As <- (alpha + beta + mu + sqrt((alpha + beta + mu)^2 - 4*alpha*beta))/(2*alpha)
	Bs <- (alpha + beta + mu - sqrt((alpha + beta + mu)^2 - 4*alpha*beta))/(2*alpha)

	# Now add the three cases
	# integral over s for s in the same interval as t, ie last two columns of the time.matrix
	P1low <- compute_function_Pi1(t = time.matrix[ ,3], t0 = time.matrix[ , 2], A = As[ ,3], B = Bs[ , 3], alpha = alpha[ , 3], Nnu0 = Nnu0[, 3], nlow) 
	P1high <- compute_function_Pi1(t = time.matrix[ ,3], t0 = time.matrix[ , 2], A = As[ ,3], B = Bs[ , 3], alpha = alpha[ , 3], Nnu0 = Nnu0[, 3], nhigh) 
	
	P1 <- P1high - P1low

	# integral for s in the interval before t: this is relevant only for death during or after exposure, otherwise is 0

	P2low <- compute_function_Pi2(t = time.matrix[ ,3], t1 = time.matrix[ ,2], t0 = time.matrix[ ,1], 
							A0 = As[ ,2], B0 = Bs[ ,2], A1 = As[ ,3], B1 = Bs[ ,3], alpha1 = alpha[ ,3], alpha0 = alpha[ ,2], Nnu0 = Nnu0[ , 2], nlow)

	P2high <- compute_function_Pi2(t = time.matrix[  ,3], t1 = time.matrix[ ,2], t0 = time.matrix[ ,1], 
							A0 = As[ ,2], B0 = Bs[ ,2], A1 = As[ ,3], B1 = Bs[ ,3], alpha1 = alpha[ ,3], alpha0 = alpha[ ,2], Nnu0 = Nnu0[ , 2], nhigh)

	P2 <- P2high - P2low

	# integral for s before exposure and t after exposure: only relvant for death after exposure

	P3low <- compute_function_Pi3(t = time.matrix[ ,3], t1 = time.matrix[ ,1], t2 = time.matrix[ ,2], A0 = As[ ,3], B0 = Bs[ ,3], 
						   A1 = As[ , 2], B1 = Bs[ ,2], alpha0 = alpha[ ,3], alpha1 = alpha[ , 2], Nnu0 = Nnu0[ , 1], nlow)
	P3high <- compute_function_Pi3(t = time.matrix[ ,3], t1 = time.matrix[ ,1], t2 = time.matrix[ ,2], A0 = As[ ,3], B0 = Bs[ ,3], 
						   A1 = As[ , 2], B1 = Bs[ ,2], alpha0 = alpha[ ,3], alpha1 = alpha[ , 2], Nnu0 = Nnu0[ , 1], nhigh)

	P3 <- P3high - P3low
	Py <- P1 + P2 + P3
	return(Py)
}


# Probability with detetion is given by unconditioned - no detection

compute_Pi_stochastic <- function(par, mu, time.matrix, drate, expInd, nlow, nhigh){

Py_0 <- compute_Pi(par, mu = 0, time.matrix, drate, expInd, nlow, nhigh)

Py_mu <- compute_Pi(par, mu = mu, time.matrix, drate, expInd, nlow, nhigh)

return(Py_0 - Py_mu)
}

#--------------------------------------------------
# Probability of size in an interval norm version ?
#--------------------------------------------------


compute_function_Pl_norm <- function(t, t0, A, B, BB, alpha, Nnu0, yl, yh ) {
	
	# s is in interval t0-t, 
	# A, B are the solutions of the quadratic equation associated to the PDE 
	# Nnu0 and alpha are usual bio par
	# n is the number of cells

	to_integrate <- function(t, s, t0, A, B, BB, alpha, Nnu0, yl, yh) {
		#Detection part
		coef <- Nnu0
		a <- exp(alpha*(A-B)*(t-s))*B - A
		b <- B*A - A*B*exp(alpha*(A-B)*(t-s))
		c <- exp(alpha*(A-B)*(t-s)) -1
		d <- B-A*exp(alpha*(A-B)*(t-s))

		pinf <- 1- B

		retval1 <- coef*(a*d-b*c)/(d*c + d^2)*((-c/d)^yl- (-c/d)^yh)
		
		# Unconditioned
		coef <- Nnu0
		a <- exp(alpha*(1-BB)*(t-s))*BB - 1
		b <- BB - BB*exp(alpha*(1-BB)*(t-s))
		c <- exp(alpha*(1-BB)*(t-s)) -1
		d <- BB-exp(alpha*(1-BB)*(t-s))

		retval2 <- coef*(a*d-b*c)/(d*c + d^2)*((-c/d)^yl- (-c/d)^yh)

		retval <- retval2 - retval1


		return(retval/pinf)
	}
	retval <-  apply(cbind(t, t0, A, B, BB, alpha, Nnu0, yl, yh), 1, 
				function(x) integrate(to_integrate, x[2], x[1], t = x[1], A = x[3], B = x[4], BB = x[5], alpha = x[6], Nnu0 =x[7],
										 yl = x[8], yh = x[9] )$value)
	return(retval)
}



#----------------------------------------------------------------------------
# Two intervals: time of origin s and t are in two consecutive intervals
# (before & during or during & after exposure => use parameters accordingly)

compute_function_P2_norm <- function(t, t1, t0, A0, B0, A1, B1, BB0, BB1, alpha1, alpha0, Nnu0, yl, yh){

	# s is in interval t0-t1, A0, B0, Nnu0 are the solutions of the quadratic eq in the interval of s
	# A1, B1, alpha1 are the solutions in the interval of t

	to_integrate <- function(t, s, t1, A0, B0, A1, B1, BB0, BB1, alpha1, alpha0, Nnu0, yl, yh) {

		# Detection part
		coef <- Nnu0
		F1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-B1)*B0 + (B1-B0)*A0
		G1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-A1)*B0 + (A1-B0)*A0
		H1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-B1) + (B1-B0)
		K1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-A1) + (A1-B0)


		a <- exp(alpha1*(A1-B1)*(t-t1))*F1 - G1
		b <- B1*G1 - A1*F1*exp(alpha1*(A1-B1)*(t-t1))
		c <- exp(alpha1*(A1-B1)*(t-t1))*H1 - K1
		d <- B1*K1-A1*H1*exp(alpha1*(A1-B1)*(t-t1))

		pinf <- (H1-F1)/H1
		retval1 <- coef*(a*d-b*c)/(d*c + d^2)*((-c/d)^yl- (-c/d)^yh)

		# Unconditioned part
		coef <- Nnu0
		F1 <- exp(alpha0*(1-BB0)*(t1-s))*(1-BB1)*BB0 + (BB1-BB0)
		G1 <- (1-BB0)
		H1 <- exp(alpha0*(1-BB0)*(t1-s))*(1-BB1) + (BB1-BB0)
		K1 <- (1-BB0)


		a <- exp(alpha1*(1-BB1)*(t-t1))*F1 - G1
		b <- BB1*G1 - F1*exp(alpha1*(1-BB1)*(t-t1))
		c <- exp(alpha1*(1-BB1)*(t-t1))*H1 - K1
		d <- BB1*K1-H1*exp(alpha1*(1-BB1)*(t-t1))

		retval2 <- coef*(a*d-b*c)/(d*c + d^2)*((-c/d)^yl- (-c/d)^yh)

		retval <- retval2-retval1

		return(retval/pinf)
	}
	retval <-  apply(cbind(t, t1, t0, A0, B0, A1, B1, BB0, BB1, alpha1, alpha0, Nnu0, yl, yh ), 1, 
				function(x) integrate(to_integrate, x[3], x[2], t = x[1], t1 = x[2], A0 = x[4], B0 = x[5], A1 = x[6], B1 = x[7], 
								BB0 = x[8], BB1 = x[9], alpha1 = x[10], alpha0 = x[11], Nnu0 =x[12], yl = x[13], yh = x[14] )$value)


	return(retval)
}

#---------------------------------------------------------------------------------
# Three intervals: time of origin s is in the first interval, ie before exposure
# and t is third interval, ie after exposure, 
# before and after exposure have same bio parameters

compute_function_P3_norm <- function(t, t1, t2, A0, B0, A1, B1, BB0, BB1, alpha0, alpha1, Nnu0, yl, yh){

	# s is in interval 0-t1 and t in interval t2-infinity
	# A0, B0, alpha0, Nnu0 are the solutions for both the intervals of s and t (before and after exposure)
	# A1, B1, alpha1, for the interval inbetween (during exposure)



	to_integrate <- function(t, s, t1, t2, A0, B0, A1, B1, BB0, BB1, alpha0, alpha1, Nnu0, yl, yh) {
		
		# Detection part
		coef <- Nnu0

		F1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-B1)*B0 + (B1-B0)*A0
		G1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-A1)*B0 + (A1-B0)*A0
		H1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-B1) + (B1-B0)
		K1 <- exp(alpha0*(A0-B0)*(t1-s))*(A0-A1) + (A1-B0)

		F2 <- exp(alpha1*(A1-B1)*(t2-t1))*(A1-B0)*F1 + (B0-B1)*G1
		G2 <- exp(alpha1*(A1-B1)*(t2-t1))*(A1-A0)*F1 + (A0-B1)*G1
		H2 <- exp(alpha1*(A1-B1)*(t2-t1))*(A1-B0)*H1 + (B0-B1)*K1
		K2 <- exp(alpha1*(A1-B1)*(t2-t1))*(A1-A0)*H1 + (A0-B1)*K1

		pinf <- (H2-F2)/H2		

		a <- exp(alpha0*(A0-B0)*(t-t2))*F2 - G2
		b <- B0*G2 - A0*F2*exp(alpha0*(A0-B0)*(t-t2))
		c <- exp(alpha0*(A0-B0)*(t-t2))*H2 - K2
		d <- B0*K2-A0*H2*exp(alpha0*(A0-B0)*(t-t2))

		retval1 <- coef*(a*d-b*c)/(d*c + d^2)*((-c/d)^yl- (-c/d)^yh)


		# Uncodnitioned part
		coef <- Nnu0

		F1 <- exp(alpha0*(1-BB0)*(t1-s))*(1-BB1)*BB0 + (BB1-BB0)
		G1 <- (1-BB0)
		H1 <- exp(alpha0*(1-BB0)*(t1-s))*(1-BB1) + (BB1-BB0)
		K1 <- (1-BB0)

		F2 <- exp(alpha1*(1-BB1)*(t2-t1))*(1-BB0)*F1 + (BB0-BB1)*G1
		G2 <- (1-BB1)*G1
		H2 <- exp(alpha1*(1-BB1)*(t2-t1))*(1-BB0)*H1 + (BB0-BB1)*K1
		K2 <- (1-BB1)*K1
	

		a <- exp(alpha0*(1-BB0)*(t-t2))*F2 - G2
		b <- BB0*G2 - F2*exp(alpha0*(1-BB0)*(t-t2))
		c <- exp(alpha0*(1-BB0)*(t-t2))*H2 - K2
		d <- BB0*K2-H2*exp(alpha0*(1-BB0)*(t-t2))

		retval2 <- coef*(a*d-b*c)/(d*c + d^2)*((-c/d)^yl- (-c/d)^yh)

		retval <- retval2 -retval1

		return(retval/pinf)
	}
	retval <-  apply(cbind(t, t1, t2, A0, B0, A1, B1, BB0, BB1, alpha0, alpha1, Nnu0, yl, yh), 1, 
					function(x) integrate(to_integrate, 0, x[2], t = x[1], t1 = x[2], t2 = x[3], A0 = x[4], B0 = x[5], 
							A1 = x[6], B1 = x[7], BB0 = x[8], BB1 = x[9], alpha0 = x[10], alpha1 = x[11], 
							Nnu0 =x[12], yl = x[13], yh = x[14] )$value)


	return(retval)

}




#---------------------------------------------------------------
# time.matrix is supposed to be in msce format, that is 
# [0, 0, t] if death before exposure
# [0, tb, t] if death during exposure
# [tb, te, t] if death after exposure
# expInd is boolean vector to identify the interval in which exposure takes place, ie
# [0, 0, 0] if death before exposure
# [0, 0, 1] if death during exposure
# [0, 1, 0] if death after exposure


# already vectorial

compute_Pi_norm <- function(par, mu, time.matrix, drate, expInd, nlow, nhigh) {

	# distinguish three cases death before, during or after exposure: booleans 

	nRats <- dim(time.matrix)[1]
	nTimesteps <- 3

	# prepare parameters 
	X0 <- exp(par[1])
  	Y1 <-  par[2]
  	Y2 <- par[3]
  	gam0 <- par[4]
  	gam1 <- par[5]
  	gam2 <- par[6]
	alpha0 <- par[7]

	alpha <- matrix(alpha0, nrow = nRats, ncol = nTimesteps)
	Nnu0 <- matrix(X0,nrow= nRats,ncol= nTimesteps) + X0*Y1*drate*exp(-Y2*drate)*expInd  # initiation
	gamma <- matrix(gam0,nrow= nRats,ncol= nTimesteps) + gam2*(1-exp(-gam1/gam2*drate))*expInd # Net growth 
  	beta <- alpha - gamma 

	# solutions of the quadratic eq associated to the PDE 
	As <- (alpha + beta + mu + sqrt((alpha + beta + mu)^2 - 4*alpha*beta))/(2*alpha)
	Bs <- (alpha + beta + mu - sqrt((alpha + beta + mu)^2 - 4*alpha*beta))/(2*alpha)

	#Solution of equation without detection: A =1, B
	BBs <- (alpha + beta - sqrt((alpha + beta)^2 - 4*alpha*beta))/(2*alpha)


	# Now add the three cases
	# integral over s for s in the same interval as t, ie last two columns of the time.matrix
	P1 <- compute_function_Pl_norm(t = time.matrix[ ,3], t0 = time.matrix[ , 2], A = As[ ,3], B = Bs[ , 3], BB = BBs[ , 3], alpha = alpha[ , 3], Nnu0 = Nnu0[, 3], yl = nlow, yh = nhigh) 

	# integral for s in the interval before t: this is relevant only for death during or after exposure, otherwise is 0

	P2 <- compute_function_P2_norm (t = time.matrix[ ,3], t1 = time.matrix[ ,2], t0 = time.matrix[ ,1], 
							A0 = As[ ,2], B0 = Bs[ ,2], A1 = As[ ,3], B1 = Bs[ ,3], BB0 = BBs[ , 2], BB1 = BBs[ , 3],
							alpha1 = alpha[ ,3], alpha0 = alpha[ ,2], Nnu0 = Nnu0[ , 2], yl = nlow, yh = nhigh)


	# integral for s before exposure and t after exposure: only relvant for death after exposure

	P3 <- compute_function_P3_norm(t = time.matrix[ ,3], t1 = time.matrix[ ,1], t2 = time.matrix[ ,2], A0 = As[ ,3], B0 = Bs[ ,3], 
						   A1 = As[ , 2], B1 = Bs[ ,2], BB0 = BBs[ , 3], BB1 = BBs[ , 2], alpha0 = alpha[ ,3], alpha1 = alpha[ , 2], 
						Nnu0 = Nnu0[ , 1], yl = nlow, yh = nhigh)

	Py <- P1 + P2 + P3
	return(Py)
}

















#------------------------------------------------------
# probability of number of cells in an interval numeric
#------------------------------------------------------
# Since integrate does not properly converge, to avaoid numerica problems 
# we compute the probability of number of TICs in an interval as 
# the sum of the probabilities over all y in the interval


compute_Pyl <- function(par, mu, time.matrix, drate, expInd, yl, yh) {

	# distinguish three cases death before, during or after exposure: booleans 
	#during <- which(time.matrix[, 1] == 0 & time.matrix[ ,2] != 0)
	after <- which(time.matrix[, 1] != 0)

	nRats <- dim(time.matrix)[1]
	nTimesteps <- 3

	# prepare parameters 
	X0 <- exp(par[1])
  	Y1 <-  par[2]#exp(par[2])
  	Y2 <- par[3]
  	gam0 <- par[4]
  	gam1 <- par[5]
  	gam2 <- par[6]
	alpha0 <- par[7]

	alpha <- matrix(alpha0, nrow = nRats, ncol = nTimesteps)
	Nnu0 <- matrix(X0,nrow= nRats,ncol= nTimesteps) + X0*Y1*drate*exp(-Y2*drate)*expInd # matrix(X0,nrow= nRats,ncol= nTimesteps) + X0*Y1*drate*exp(-Y2*drate)*expInd # initiation
	gamma <- matrix(gam0,nrow= nRats,ncol= nTimesteps) + gam2*(1-exp(-gam1/gam2*drate))*expInd # Net growth 
  	beta <- alpha - gamma


	# sum over the interval
	Py <- numeric(length= nRats)
	for (iter in c((yl+1): yh) ) {
		tryCatch({
			Py <- Py + compute_Py(par , mu = mu, time.matrix, drate, expInd, n = iter)
			}, 
			error=function(e){cat("ERROR :",conditionMessage(e), iter, "\n")})

	}
	return(Py)
}



compute_Pyl_stochastic <- function(par, mu, time.matrix, drate, expInd, yl, yh){
	Pyl_0 <- compute_Pyl(par, mu = 0, time.matrix, drate, expInd, yl, yh)
	Pyl_mu <- compute_Pyl(par, mu = mu, time.matrix, drate, expInd, yl, yh)

	return(Pyl_0-Pyl_mu)

}




#---------------------------------------------------------------------------
# Expected number of TICs per (detected) clone
#-----------------------------------------------------------------------------
# Expected hyperplasia size is first derivative of the survival function
# as explained in the appendix of the paper
# Again integrate over the time of origin s obtaining three cases according 
# to the relative position of t and s
#-------------------------------------------------------------------------
# One interval: time of origin of tumor s and t are in the same interval 
# (before, during or after exposure => use parameters accordingly)

compute_function_Ey1 <- function(t, t0, A, B, alpha, Nnu0) {
	
	# s is in interval t0-t, 
	# A, B are the solutions of the quadratic equation associated to the PDE 
	# Nnu0 and alpha are usual bio par
	# n is the number of cells

	to_integrate <- function(t, s, t0, A, B, alpha, Nnu0) {
		coef <- Nnu0
		a <- exp(alpha*(A-B)*(t-s))*B - A
		b <- B*A - A*B*exp(alpha*(A-B)*(t-s))
		c <- exp(alpha*(A-B)*(t-s)) -1
		d <- B-A*exp(alpha*(A-B)*(t-s))

		retval <- (a*d-b*c)/((c+d)^2)
		return(coef*retval)
	}
	retval <-  apply(cbind(t, t0, A, B, alpha, Nnu0), 1, function(x) integrate(to_integrate, x[2], x[1], t = x[1], A = x[3], B = x[4], alpha = x[5], Nnu0 =x[6])$value)
	return(retval)
}



#----------------------------------------------------------------------------
# Two intervals: time of origin s and t are in two consecutive intervals
# (before & during or during & after exposure => use parameters accordingly)

compute_function_Ey2 <- function(t, t1, t0, A0, B0, A1, B1, alpha1, Nnu0){

	# s is in interval t0-t1, A0, B0, Nnu0 are the solutions of the quadratic eq in the interval of s
	# A1, B1, alpha1 are the solutions in the interval of t

	to_integrate <- function(t, s, t1, A0, B0, A1, B1, alpha1, Nnu0) {
		coef <- Nnu0
		F1 <- exp(alpha1*(A1-B1)*(t1-s))*(A0-B1)*B0 + (B1-B0)*A0
		G1 <- exp(alpha1*(A1-B1)*(t1-s))*(A0-A1)*B0 + (A1-B0)*A0
		H1 <- exp(alpha1*(A1-B1)*(t1-s))*(A0-B1) + (B1-B0)
		K1 <- exp(alpha1*(A1-B1)*(t1-s))*(A0-A1) + (A1-B0)


		a <- exp(alpha1*(A1-B1)*(t-t1))*F1 - G1
		b <- B1*G1 - A1*F1*exp(alpha1*(A1-B1)*(t-t1))
		c <- exp(alpha1*(A1-B1)*(t-t1))*H1 - K1
		d <- B1*K1-A1*H1*exp(alpha1*(A1-B1)*(t-t1))

		retval <- (a*d-b*c)/((c+d)^2)
		return(coef*retval)

	}
	retval <-  apply(cbind(t, t1, t0, A0, B0, A1, B1, alpha1, Nnu0), 1, 
				function(x) integrate(to_integrate, x[3], x[2], t = x[1], t1 = x[2], A0 = x[4], B0 = x[5], A1 = x[6], B1 = x[7], alpha1 = x[8], Nnu0 =x[9])$value)


	return(retval)
}

#---------------------------------------------------------------------------------
# Three intervals: time of origin s is in the first interval, ie before exposure
# and t is third interval, ie after exposure, 
# before and after exposure have same bio parameters

compute_function_Ey3 <- function(t, t1, t2, A0, B0, A1, B1, alpha0, alpha1, Nnu0){

	# s is in interval 0-t1 and t in interval t2-infinity
	# A0, B0, alpha0, Nnu0 are the solutions for both the intervals of s and t (before and after exposure)
	# A1, B1, alpha1, for the interval inbetween (during exposure)



	to_integrate <- function(t, s, t1, t2, A0, B0, A1, B1, alpha0, alpha1, Nnu0) {

		coef <- Nnu0

		F1 <- exp(alpha1*(A1-B1)*(t1-s))*(A0-B1)*B0 + (B1-B0)*A0
		G1 <- exp(alpha1*(A1-B1)*(t1-s))*(A0-A1)*B0 + (A1-B0)*A0
		H1 <- exp(alpha1*(A1-B1)*(t1-s))*(A0-B1) + (B1-B0)
		K1 <- exp(alpha1*(A1-B1)*(t1-s))*(A0-A1) + (A1-B0)

		F2 <- exp(alpha0*(A0-B0)*(t2-t1))*(A1-B0)*F1 + (B0-B1)*G1
		G2 <- exp(alpha0*(A0-B0)*(t2-t1))*(A1-A0)*F1 + (A0-B1)*G1
		H2 <- exp(alpha0*(A0-B0)*(t2-t1))*(A1-B0)*H1 + (B0-B1)*K1
		K2 <- exp(alpha0*(A0-B0)*(t2-t1))*(A1-A0)*H1 + (A0-B1)*K1



		a <- exp(alpha0*(A0-B0)*(t-t2))*F2 - G2
		b <- B0*G2 - A0*F2*exp(alpha0*(A0-B0)*(t-t2))
		c <- exp(alpha0*(A0-B0)*(t-t2))*H2 - K2
		d <- B0*K2-A0*H2*exp(alpha0*(A0-B0)*(t-t2))

		retval <- (a*d-b*c)/((c+d)^2)
		return(coef*retval)
	}
	retval <-  apply(cbind(t, t1, t2, A0, B0, A1, B1, alpha0, alpha1, Nnu0), 1, function(x) integrate(to_integrate, 0, x[2], t = x[1], t1 = x[2], t2 = x[3], A0 = x[4], B0 = x[5], A1 = x[6], B1 = x[7], alpha0 = x[8], alpha1 = x[9], Nnu0 =x[10] )$value)


	return(retval)

}



#---------------------------------------------------------------
# time.matrix is supposed to be in msce format, that is 
# [0, 0, t] if death before exposure
# [0, tb, t] if death during exposure
# [tb, te, t] if death after exposure
# expInd is boolen vector to identify the interval in which exposure takes place, ie
# [0, 0, 0] if death before exposure
# [0, 0, 1] if death during exposure
# [0, 1, 0] if death after exposure


# already vectorial

compute_Ey <- function(par, mu, time.matrix, drate, expInd) {

	# distinguish three cases death before, during or after exposure: booleans 
	#during <- which(time.matrix[, 1] == 0 & time.matrix[ ,2] != 0)
	after <- which(time.matrix[, 1] != 0)

	nRats <- dim(time.matrix)[1]
	nTimesteps <- 3

	# prepare parameters 
	X0 <- exp(par[1])
  	Y1 <-  par[2]#exp(par[2])
  	Y2 <- par[3]
  	gam0 <- par[4]
  	gam1 <- par[5]
  	gam2 <- par[6]
	alpha0 <- par[7]

	alpha <- matrix(alpha0, nrow = nRats, ncol = nTimesteps)
	Nnu0 <- matrix(X0,nrow= nRats,ncol= nTimesteps) + X0*Y1*drate*exp(-Y2*drate)*expInd  # initiation
	gamma <- matrix(gam0,nrow= nRats,ncol= nTimesteps) + gam2*(1-exp(-gam1/gam2*drate))*expInd # Net growth 
  	beta <- alpha - gamma 

	# solutions of the quadratic eq associated to the PDE 
	As <- (alpha + beta + mu + sqrt((alpha + beta + mu)^2 - 4*alpha*beta))/(2*alpha)
	Bs <- (alpha + beta + mu - sqrt((alpha + beta + mu)^2 - 4*alpha*beta))/(2*alpha)

	# Now add the three cases
	# integral over s for s in the same interval as t, ie last two columns of the time.matrix
	P1 <- compute_function_Ey1(t = time.matrix[ ,3], t0 = time.matrix[ , 2], A = As[ ,3], B = Bs[ , 3], alpha = alpha[ , 3], Nnu0 = Nnu0[, 3]) 

	# integral for s in the interval before t: this is relevant only for death during or after exposure, otherwise is 0
	P2 <- numeric(length = nRats)
	#P2[during] <- compute_function_Ey2(t = time.matrix[ during ,3], t1 = time.matrix[during ,2], t0 = time.matrix[during ,1], 
	#						A0 = As[ during ,2], B0 = Bs[ during ,2], A1 = As[ during,3], B1 = Bs[ during,3], alpha1 = alpha[ during,3], Nnu0 = Nnu0[during, 2], n[during])

	P2[after] <- compute_function_Ey2(t = time.matrix[after ,3], t1 = time.matrix[after ,2], t0 = time.matrix[after ,1], 
							A0 = As[after ,2], B0 = Bs[after ,2], A1 = As[after,3], B1 = Bs[after,3], alpha1 = alpha[after,3], Nnu0 = Nnu0[after, 2])


	# integral for s before exposure and t after exposure: only relvant for death after exposure
	P3 <- numeric(length = nRats)
	P3[after] <- compute_function_Ey3(t = time.matrix[after,3], t1 = time.matrix[after,1], t2 = time.matrix[after,2], A0 = As[after,3], B0 = Bs[after,3], 
						   A1 = As[after, 2], B1 = Bs[after,2], alpha0 = alpha[after,3], alpha1 = alpha[after, 2], Nnu0 = Nnu0[after, 1])

	Py <- P1 + P2 + P3
	return(Py)
}



compute_Ey_deterministic <- function(par, time.matrix, drate, expInd){
	Py_0 <- compute_Ey(par, mu = 0, time.matrix, drate, expInd)
	return(Py_0)
}




compute_Ey_stochastic <- function(par, mu, time.matrix, drate, expInd){

Py_0 <- compute_Ey(par, mu = 0, time.matrix, drate, expInd)

Py_mu <- compute_Ey(par, mu = mu, time.matrix, drate, expInd)

P_D <- compute_number_stochastic(par, mu, time.matrix, drate, expInd) # probability of being detected

retval <- Py_0 - Py_mu
return(retval/P_D)
}



#----------------------------------
# Likelihood functions for fitting
#----------------------------------

# model calling function

mmcall <- 0
mdl_call <- function() 
{
  mmcall <<- mmcall + 1 # global counter <<-
  if (mmcall < 10)
  {
    strg <- sprintf("Call: %d", mmcall)
    print(strg, quote = F)
  }
  else if (mmcall >= 10 & mmcall < 100)
  {
    if ((mmcall %% 10) == 0)
    {strg <- sprintf("Call: %d", mmcall)
    print(strg, quote = F)} 
  }
  else
  {
    if ((mmcall %% 100) == 0)
    {strg <- sprintf("Call: %d", mmcall)
    print(strg, quote = F)} 
  }
  return(mdl_call)
}

#----------------------------------------

# Negative likelihood in format for nlm function

nlm_loglik <- function(upar){

  	mdl_call()
	EN <- compute_number_stochastic(par = upar[1:7], mu = upar[8], time.matrix = t, drate = df$drate, expInd)
	# probability for size are needed only for rats having an hyperplasia
  	probs <- compute_Py_stochastic(par = upar[1:7], mu = upar[8], time.matrix = t[df$hyper == 1, ], drate = df$drate[df$hyper == 1], expInd = expInd[df$hyper == 1,], n = df$y[df$hyper == 1] )

	neg_log_lik <- sum(EN)- sum(log(probs))
  
	return (neg_log_lik)
}


# negative likelihood in format for bbmle function (NB Y1 is log-transformed here)

mle2_loglik <- function(X0,Y1,Y2,gam0,gam1,gam2,alpha, mu){
	mdl_call()
	upar <- c(X0,Y1,Y2,gam0,gam1,gam2,alpha)
	EN <- compute_number_stochastic(par = upar[1:7], mu = mu, time.matrix = t, drate = df$drate, expInd)
	# probability for size are needed only for rats having an hyperplasia
  	probs <- compute_Py_stochastic(par = upar[1:7], mu = mu, time.matrix = t[df$hyper == 1, ], drate = df$drate[df$hyper == 1], expInd = expInd[df$hyper == 1,], n = df$y[df$hyper == 1])

	neg_log_lik <- sum(EN)- sum(log(probs))
  
	return (neg_log_lik)
}


# Deviance

deviance_hyp <- function(upar){
	mdl_call()
	EN <- compute_number_stochastic(par = upar[1:7], mu = upar[8], time.matrix = t, drate = df$drate, expInd)
	# probability for size are needed only for rats having an hyperplasia
  	probs <- compute_Py_stochastic(par = upar[1:7], mu = upar[8], time.matrix = t[df$hyper == 1, ], drate = df$drate[df$hyper == 1], expInd = expInd[df$hyper == 1,], n = df$y[df$hyper == 1])

	neg_log_lik <- sum(EN)- sum(log(probs))
  
	return (2*neg_log_lik)
}



#------------------------------------------
# Expected and Observed
#------------------------------------------
# Compare observed cases (cases actually in the dataset)
# with cases expected by the dataset, these are given by
# function compute_number_stochastic and then summed over the classes
# except for the size classes (a posteriori classification) 
# where we sum the probabilities for each rat of having size in that size class

# The function also computes the Poisson deviance, degrees of freedom and CI for the observed cases

poisson_expobs <- function(upar, class = 1){
	
	# class is 1=  age class, 2 = exposure class, 3 = experiment class, 4 = size class, 5= finer age class (8 weeks)	

	if(class == 1){
		# age classes 1,...,12
		expcls <- c(1:12)
		observed <- numeric(12)
		expected <- numeric(12)
		cilow <- numeric(12)
		ciup <- numeric(12)
		total <- compute_number_stochastic(upar[1:7], upar[8], t, df$drate, expInd)
		degFree <- 2*length(observed)- length(upar)
		for (iter in 1:12){
			observed[iter] <- length(df$IDCase[df$hyper == 1 & df$clsAge == iter])
			EN <- total[df$clsAge == iter]
			expected[iter] <- sum(EN)
			cilow[iter] <- poisson.test(observed[iter], T = 1, alternative = "two.sided", conf.level = 0.95)$conf.int[1]
			ciup[iter] <- poisson.test(observed[iter], T = 1, alternative = "two.sided", conf.level = 0.95)$conf.int[2]
		}
		
	}
	if(class == 2){
		# exposure classes
		expcls <- c("Unexposed", "Ll", "Hl", "Hm", "Hh", "Hhage") 
		observed <- numeric(6)
		expected <- numeric(6)
		cilow <- numeric(6)
		ciup <- numeric(6)
		total <- compute_number_stochastic(upar[1:7], upar[8], t, df$drate, expInd)
		degFree <- 2*length(observed)- length(upar)

		for (iter in 1:6){
			observed[iter] <- length(df$IDCase[df$hyper == 1 & df$clsExp == expcls[iter] ])
			EN <- total[df$clsExp == expcls[iter]]
			expected[iter] <- sum(EN)
			cilow[iter] <- poisson.test(observed[iter], T = 1, alternative = "two.sided", conf.level = 0.95)$conf.int[1]
			ciup[iter] <- poisson.test(observed[iter], T = 1, alternative = "two.sided", conf.level = 0.95)$conf.int[2]
		}
		
	}
	
	if(class == 3){
		# experiment group
		expcls <- c(251, 252, 253, 254, 255, 256, 257, 258) 
		observed <- numeric(8)
		expected <- numeric(8)
		cilow <- numeric(8)
		ciup <- numeric(8)
		total <- compute_number_stochastic(upar[1:7], upar[8], t, df$drate, expInd)
		degFree <- 2*length(observed)- length(upar)

		for (iter in 1:8){
			observed[iter] <- length(df$IDCase[df$hyper == 1 & df$SUBGRP == expcls[iter] ])
			EN <- total[df$SUBGRP == expcls[iter]]
			expected[iter] <- sum(EN)
			cilow[iter] <- poisson.test(observed[iter], T = 1, alternative = "two.sided", conf.level = 0.95)$conf.int[1]
			ciup[iter] <- poisson.test(observed[iter], T = 1, alternative = "two.sided", conf.level = 0.95)$conf.int[2]
		}
		
	}
	if(class == 4){
		# size group
		expcls <- c(1:6) 
		observed <- numeric(6)
		expected <- numeric(6)
		cilow <- numeric(6)
		ciup <- numeric(6)

		degFree <- 2*length(observed)- length(upar)
				
		time.matrix <- t			
		drate <- df$drate
		ExpInd <- expInd

		ylow_num <-   c(0.5, 1.5, 2.5, 3.5, 4.5, 5.5)# lower number of cells
		yhigh_num <- c(1.5, 2.5, 3.5, 4.5, 5.5, 6.5)#compute_cells(yref, size =  1.5, dim = 2) 



		for (iter in 1:6){
			observed[iter] <- sum(df$hyper[df$hyper == 1 & df$Hsize == iter ])

			ylow <- compute_cells(yref, size = ylow_num[iter], dim = 2) + 1 # lower number of cells for each class
			yhigh <- compute_cells(yref, size = yhigh_num[iter], dim = 2) # upper number of cells for each class

			Ps <- compute_Pi_norm(upar[1:7], mu = upar[8], time.matrix, drate, expInd,	nlow = ylow, nhigh = yhigh)
			expected[iter] <- sum(Ps)


			cilow[iter] <- poisson.test(observed[iter], T = 1, alternative = "two.sided", conf.level = 0.95)$conf.int[1]
			ciup[iter] <- poisson.test(observed[iter], T = 1, alternative = "two.sided", conf.level = 0.95)$conf.int[2]
		}


		
	}

	if(class == 5){
		# finer age classes 1,...,20 of 8 weeks
		expcls <- c(1:20)
		observed <- numeric(20)
		expected <- numeric(20)
		total <- compute_number_stochastic(upar[1:7], upar[8], t, df$drate, expInd)
		cilow <- numeric(20)
		ciup <- numeric(20)
		degFree <- 2*length(observed)- length(upar)

		for (iter in 1:20){
			observed[iter] <- sum(df$hyper[df$fineAge == iter])
			EN <- abs(total[df$fineAge == iter])
			expected[iter] <- sum(EN)
			cilow[iter] <- poisson.test(observed[iter], T = 1, alternative = "two.sided", conf.level = 0.95)$conf.int[1]
			ciup[iter] <- poisson.test(observed[iter], T = 1, alternative = "two.sided", conf.level = 0.95)$conf.int[2]
		}
		
	}



	
	PoisDev <- -2*sum(log(dpois(x = observed, lambda = expected))) + 2*sum(log(dpois(x = observed, lambda = observed)))
	degFree <- degFree
	return(list(Sum = sum(expected), Classes = expcls, Obs = observed, Exp = expected, CIup = ciup, CIlow = cilow, poisDev = PoisDev, degFreedom = degFree))
}













