0. Quantum Espresso run of system with vacuum, high verbosity, +/- 3 eV [roughly 100 bands above and below LUMO], 25 eCut, 100 grid-spacing 
1. From QE output, extract occupied states, finding a window of +/- 1.5 eV around Fermi level
2. Shift data to center and make the occupied states symmetric around the H-L point
3. Set up both cell parameters, and FFT grid points spacing (~0.4 angstrom) 
4. Produce real and imaginary electronic EVCs for each k-Gamma point in momentum space
5. produce overlap of $\phi_i(\vec{x})\phi_j(\vec{x})$ in real space projection for ~10 orbitals
6. shift the densities in (x,y,z) space, such that the densities are centered in the cell [compensation for edge shift due to FFT grid]
7. trim the XYZ periodic box, producing a fixed box
8. produce decomposed phi(l,x,y,z) for each orbital, where l is the index of the orbital 
9. parameterize cutoffs for the box, picking limits where density is above 1% 
10. perform Matsubara transformation, with some number of frequencies, and some temp. eV spacing 
11. produce the Matsubara Green's function G(iw) for each orbital 
12. [memory/storage hard step] decompose the output into eigenvalues and eigenvectors, producing the spectral function A(iw) for each orbital, diagonalizing the matrices
    - for each frequency iw, we need e_i(w)\phi_i 
13. grab the Bosonic m-frequencies, which are the Matsubara frequencies, and the corresponding eigenvalues
14. use the found functions A to compute the effective action for the system, which is given by: 
    - \int D A_0 exp[ A^* (\nabla^2 + W) A_0 ] : A^*_0 ~ \eta(0, \frac{1}{\sqrt{2 \lambda}}
15. compute <a^{+}_i(\tau),a_i(\tau)> 
    - where a_i are the creation/annihilation operators for the orbitals, and <...> is the expectation value
16. average propogated waves and orbitals 
    - this is the final step where we average the results over the ensemble of states
    - produces a final averaged wave-function or density profile via lattice-grid method of quantum monte carlo 

