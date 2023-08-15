# Smallest Eigenvalues via Deflation

A MATLAB implementation for computing the `N` smallest eigenvalues (in modulus) of a symmetric matrix.

## Background

The power method naturally converges to the eigenvalue of largest modulus, making the smallest eigenvalues directly inaccessible. This project combines three classical ideas to recover them:

1. **Spectral shift-and-square.** For a symmetric matrix `A`, the matrix `tI − A²` shares the eigenvectors of `A`, while its dominant eigenvalue corresponds to the *smallest* eigenvalue of `A` in modulus (for a sufficiently large shift `t`). Applying the power method to this transformed operator therefore yields the smallest eigenvalue of `A`.

2. **Inverse iteration with shift.** Once an approximate eigenvalue is found, an inverse power iteration with a Rayleigh-style shift sharpens both the eigenvalue and its associated eigenvector.

3. **Wielandt deflation.** After an eigenpair is computed, the matrix is deflated by removing the contribution of the found eigenvector, producing a smaller matrix whose spectrum is the remaining one. Repeating the procedure on the deflated matrix yields the next smallest eigenvalue, and so on for the first `N`.

The combination provides a self-contained alternative to MATLAB's built-in `eigs` for the smallest part of the spectrum, useful in didactic and ill-conditioned settings.

## Usage

The main routine takes a square symmetric matrix `B` and an integer `N`, and returns the matrix `U` of approximate eigenvectors together with a diagonal matrix of the `N` smallest eigenvalues. A driver script generates a random symmetric test matrix with prescribed spectrum and compares the result against `eigs`.

## Requirements

MATLAB (no toolboxes required).
