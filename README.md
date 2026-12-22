# Weak Scalability analysis for time parallel Schwarz

This repository contains the code for the paper *Weak scalability of time parallel Schwarz methods for parabolic optimal control problems*, 2026 [arXiv](https://arxiv.org/abs/2603.07768)

## Theoretical part

`Figure_NormBounds.m`: Script to compare two bounds (infinity norm and 2-norm) with the spectral radius. This corresponds to *Figures 2* and *3* in the paper. 


`Plot_widetilderho.m`: Script to illustrate our bound
$\widetilde \rho$ with respect to the eigenvalues $\lambda_m$ for four penalization parameter $\nu$ and four time window size $\Delta t$. This corresponds to *Figure 4* in the paper.


`Figure_Spectra.m`: Script to illustrate the clustering
of the eigenvalues of the iteration matrix $T_{N,m}^{\text{PS}}$ for the smallest eigenvalue $\lambda_1$ and the largest eigenvalue $\lambda_M$. This corresponds to *Figure 5* in the paper.  




## Basic function

`A1d.m`: Function to generate centered finite difference of $\partial_{xx}$ for meshsize $h$ and $J$ points with homogeneous Dirichlet boundary conditions.


`A1dadv.m`: Function to generate finite difference approximation of $c\partial_x - \kappa\partial_{xx}$ with $c>0$ and $\kappa>0$ for meshsize $h$ and $J$ points with homogeneous Dirichlet boundary. Centered finite difference for $\partial_{xx}$ and upwind for $\partial_x$.


`BuildCNMatrix.m`: Function to build the matrix $M$ to solve the problem $MX = F$ with 

$$
X = \begin{bmatrix}Y\\ P\end{bmatrix}
$$ 

for both heat and advection-diffusion constraints. The time integration scheme is Crank-Nicolson. There are four components in the matrix 

$$
M = \begin{bmatrix}
M11 & M12\\ 
M21 & M22
\end{bmatrix}.
$$ 

The first block of $M11$ and $M12$ and the last block of $M21$ and $M22$ are specially adapted to different transmission conditions. 


`BuildCNRHS.m`: Function to build the vector $F$ to solve the problem $MX = F$. There are two components in the vector
$$
F = \begin{bmatrix}F1\\ F2\end{bmatrix},
$$ 
where $F1$ corresponds to the right-hand side of the state $Y$; $F2$ corresponds to the right-hand side of the adjoint $P$.


`Computebound.m`: Function to compute the spectral radius for the iteration matrix $\rho(T_{N,m}^{\text{PS}})$ at the continuous level, and two different norms: infinity norm $\|T_{N,m}^{\text{PS}}\|_{\infty}$ and 2-norm $\widetilde\rho(\lambda_m)$ for a given eigenvalue $\lambda_m$.


`pexa.m`: Manufactured solution for $p$.


`yexa.m`: Manufactured solution for $y$.


`yhat.m`: Target function for manufactured solutions.


`yhathc.m`: Heating-cooling target function.


`TPSsolve.m`: One iteration of time parallel Schwarz solve and returns both interface data and volume solution.Interface unknowns g = [gy(:); gp(:)] with gy, gp of size (Nx-1) x (Ntw-1). gy(:, m) = y($T_m$) from window $m$ to window $m+1$, gp(:, m) = p($T_m$) from window $m+1$ to window $m$. The fixed point (I-R)g=b with b=TPSsub(0,...,F), and can be solved by GMRES with the operator g->g-TPSsub(g,...,0).


`LinSolConst.m`: Function to solve linear correction system in the control box constraint case within the semi-smooth Newton iteration. This is used in the first strategy.


`SemismoothNewton.m`: Function to use semi-smooth Newton method to solve for box constraint on the control variable. The matrix H is to check pointwise whether the control is within the feasible set, thus only contains 0 and 1. This is used in the second strategy.




## Manufactured solutions

We use manufactured solutions to test our numerical scheme. These solutions are

$$
\begin{aligned}
y(x, t)&=\sin(\pi x)\left(te^{-\pi^2t} - \frac{e^{-\pi^2T}}{1+\pi^2T}t\right), 
\\
p(x, t)&=\nu\sin(\pi x)\left(e^{-\pi^2t} - e^{-\pi^2T} \frac{1+\pi^2t}{1+\pi^2T}\right),
\\
\hat y(x, t) &= \nu\sin(\pi x)\left(\left(\frac t{\nu} + 2\pi^2\right)e^{-\pi^2t} - e^{-\pi^2T}\frac{\frac t{\nu} + \pi^4 t}{1+\pi^2T}\right).
\end{aligned}
$$


`CNcvtest.m`: Script to illustrate the convergence for both state $y$ and adjoint $p$ using manufactured solutions and a specific target $\hat y$. We use optimize-then-discretize approach for the OCP with heat constraint.


`PlotHeat1dWS.m`: Script to illustrate the weak scalability with manufactured solutions, and the comparaison of spectral radius, infinity norm with our   bound. This corresponds to *Figure 6* in the paper.


## Heating-cooling test

We consider a special target function, that is, a periodic heating-cooling target

$$
\hat y(x, t) = 10\sum_{n=1}^N \exp\left(-50\left(\left(x - \frac L2\right)^2 + \left(t - \frac{(2n-1)\Delta t}2\right)^2\right)\right).
$$

`PlotHeatCool4per.m`: Script to illustrate the fully discrete global solutions for a four period case $N=4$. This corresponds to *Figure 7* in the paper.


`HeatCool.m`: Script to generate data of the weak scalability test for the optimal control problem with a one-dimensional heat equation as the PDE constraint and a specific periodic heating-cooling target. If the data has already been generated, it will automatically use `PlotHeatCoolWS.m` to plot the weak scalability result.


`PlotHeatCoolWS.m`: Script to illustrate the weak scalability result. If the data is not available, it will automatically run the script `HeatCool.m` to first generate data. This corresponds to *Figure 8* in the paper.



We consider a box constraint for the control variable with the admissible set $U_{\text{ad}} := \left\{v\in L^2(Q):\; \ u_{\min} \leq v\leq u_{\max}\right\}$.


`PlotHeatCoolConst4per.m`: Script to illustrate the fully discrete global solutions in the box constraint case for $N=4$. This corresponds to *Figure 9* in the paper.


`HeatCoolConst.m`: Script to generate data of the weak scalability test with control constraints using the first strategy mentioned in the paper, that is, first use semi-smooth Newtwon as an outer loop and then TPS as an inner loop for each local linear correction system. This corresponds to *Table 1* in the paper.


`HeatCoolConst2.m`: Script to generate data of the weak scalability test with control constraints using the second strategy mentioned in the paper, that is, first use TPS as an outer loop and then semi-smooth Newtwon as an inner loop for each local nonlinear problem. If the data is not available, it will automatically run the script `PlotHeatCoolConst2WS.m` to first generate data. 


`PlotHeatCoolConst2WS.m`: Script to illustrate the weak scalability result. If the data is not available, it will automatically run the script `HeatCoolConst2.m` to first generate data. This corresponds to *Figure 10* in the paper.




## Advection-diffusion

`AdvDiff1d.m`: Script to generate data of the weak scalability test for the optimal control problem with a one-dimensional advection-diffusion equation as the PDE constraint. If the data has already been generated, it will automatically use `PlotAdvDiff1dWS.m` to plot the weak scalability result.


`PlotAdvDiff1dWS.m`: Script to illustrate the weak scalability result. If the data is not available, it will automatically run the script `AdvDiff1d.m` to first generate data. This corresponds to *Figure 11* in the paper.
