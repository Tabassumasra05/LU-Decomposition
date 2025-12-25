# LU Decomposition Linear Equation Solver

A C-based implementation of **Doolittle's Algorithm** for LU Decomposition. This program factors a square matrix $A$ into a lower triangular matrix ($L$) and an upper triangular matrix ($U$) to solve the system of linear equations $Ax = b$.



## 📖 How it Works

The solver follows these mathematical steps:
1. **Decomposition**: Factors $A$ such that $A = LU$.
2. **Forward Substitution**: Solves $Ly = b$ to find the intermediate vector $y$.
3. **Backward Substitution**: Solves $Ux = y$ to find the final solution vector $x$.

> **Note:** This implementation assumes the diagonal elements of $L$ are 1 ($L_{ii} = 1$).

---

## 🛠 Features
* **Dynamic Memory**: Handles any $n \times n$ matrix size using `malloc`.
* **File-Based I/O**: Reads system data from `input.txt` and writes results to `output.txt`.
* **Memory Management**: Fully frees all dynamically allocated memory to prevent leaks.


