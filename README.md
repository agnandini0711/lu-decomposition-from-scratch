# LU Decomposition with Partial Pivoting (Python)

## Overview

This project implements LU factorization with partial pivoting from scratch in Python.

Given a square matrix A, the algorithm computes:

PA = LU

Where:
- P is a permutation matrix
- L is a lower triangular matrix
- U is an upper triangular matrix

The project also includes:
- Forward substitution
- Backward substitution
- Solving linear systems using LU
- Relative backward error computation
- Relative residual computation

---

## Files

- helper_functions.py → Core implementation of LU factorization and related utilities
- results.ipynb → Experimental evaluation and benchmarking
- requirements.txt → Project dependencies

---

## Mathematical Background

LU Decomposition factorizes a matrix A into the product of a lower and upper triangular matrix (with pivoting for numerical stability).

This method is commonly used for:
- Solving linear systems
- Matrix inversion
- Determinant computation
- Numerical linear algebra algorithms

---

## Implementation Details

- Partial pivoting is used for numerical stability.
- The implementation avoids using high-level decomposition utilities.
- Forward and backward substitution are implemented explicitly.
- Relative backward error and residual are computed to evaluate accuracy.

---

## How to Run

1. Install dependencies:

pip install -r requirements.txt

2. Open the notebook:

jupyter notebook results.ipynb

---

## Key Learnings

- Translating mathematical algorithms into structured code
- Understanding numerical stability through pivoting
- Observing empirical time complexity behavior
- Comparing theoretical expectations with computational performance

---

## Author

Nandini Agarwal  
MSc Data Science – Chennai Mathematical Institute
