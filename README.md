# PIQMC

Quantum Field Monte Carlo for Path Integral Sampling of Gauge Fields constructed from KS Orbitals 

## Overview

This code performs Monte Carlo sampling over quantum field states using Box-Muller transform and the tried-and-tested RANLUX PRNG algorithm to provide Gaussian sampling over an action matrix; a quadratic form of a gauge field over a kernel constructed from KS orbitals and eigenvalues, providing a positive-definite and real symmetric in Matsubara space. 

The MC step of sampling over Gauge field configurations  effectively draws from the system ensemble defined by this quadratic action, 
$$
A^*_0 [\nabla^2 + W_{xy}(\omega_m)] A_0, for A^*_0 ~ \eta(0, \frac{1}{\sqrt{2 \lambda}
$$
in other words, a Quantum lattice MC method over some w(:) omega frequencies.
