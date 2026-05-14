# Optimal Rank Selection for Non-negative Matrix Factorization via L2,0-Norm Regularization

[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](https://opensource.org/licenses/MIT)
[![MATLAB](https://img.shields.io/badge/MATLAB-R2021a+-blue.svg)](https://www.mathworks.com/products/matlab.html)
<!-- [![Paper](https://img.shields.io/badge/Paper-ArXiv-red.svg)](your_paper_link_here) -->

This repository contains the official MATLAB implementation of the paper **"Optimal Rank Selection for Non-negative Matrix Factorization via $\ell_{2,0}$-Norm Regularization"**.

## 📖 Introduction

Non-negative Matrix Factorization (NMF) is a powerful tool for dimensionality reduction, but determining the optimal decomposition rank $r$ remains a challenge. Traditional methods are computationally expensive and lack theoretical guarantees.

To fundamentally resolve this, we propose a novel NMF optimization model enhanced with $\ell_{2,0}$-norm regularization. By heavily penalizing the number of non-zero columns, our model strictly induces column sparsity, automatically filters out redundant latent factors, and directly outputs the optimal decomposition rank.

## ✨ Core Optimization Problem

Our model solves the following highly non-convex and non-smooth problem:

$$ \min_{U \in \mathbb{R}_+^{n \times r}, V \in \mathbb{R}_+^{m \times r}} \Phi_{\lambda,\mu}(U,V) := \frac{1}{2}\|X-UV^\top\|_F^2 + \frac{\mu}{2}\left( \|U\|_F^2 + \|V\|_F^2 \right) + \lambda\left( \|U\|_{2,0} + \|V\|_{2,0} \right) $$

## 🚀 Key Features

*   **Theoretical Guarantee:** Global optimal solution accurately reveals the underlying true optimal rank.
*   **Global Convergence:** Based on the Kurdyka-Łojasiewicz (KL) property, the generated sequence converges entirely to a critical point.
*   **Efficient Algorithms:** Includes a Proximal Gradient Method (PGM) and a heavily accelerated Newton-like method.
*   **Highly Optimized Implementation:** The MATLAB codebase is rigorously optimized. It avoids inefficient `for` loops through extensive **vectorized operations** and leverages **sparse matrix handling** to ensure scalability and speed on large-scale datasets.

## 📂 Repository Structure

*   `main.m`: The main entry script to run the optimal rank selection demo.
*   `/algorithms`: Core algorithmic functions.
    *   `L20_NMF_PGM.m`: Proximal Gradient Method implementation.
    *   `L20_NMF_Newton.m`: Second-order Newton-like method implementation.
*   `/utils`: Helper functions for objective value calculation, stopping criteria, and metric evaluation.
*   `/data`: Sample datasets (or `.mat` files) for quick testing.

## ⚙️ Getting Started

### Prerequisites

*   MATLAB (Tested on R2025b and later)
*   Optimization Toolbox (Optional, depending on your specific baseline comparisons)

### Quick Run

1. Clone this repository or download the ZIP file.
2. Open MATLAB and navigate to the downloaded repository folder.
3. Run the `main.m` script directly in the MATLAB Command Window:


% Run the main script
main
