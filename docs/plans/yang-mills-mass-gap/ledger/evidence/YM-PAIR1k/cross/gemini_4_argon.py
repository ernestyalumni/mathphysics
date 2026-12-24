import sys
import numpy as np
from scipy.special import i0e, i1e
from scipy.linalg import svdvals

def compute_rho(r, u, v, beta=2.3898, n_theta=22, n_phi=40):
    # Gauss-Legendre quadrature on theta in [0, pi/2]
    xi, w_xi = np.polynomial.legendre.leggauss(n_theta)
    theta = 0.25 * np.pi * (xi + 1.0)
    w_theta = 0.25 * np.pi * w_xi * np.sin(theta) * np.cos(theta)
    
    # Periodic trapezoidal rule on phi in [0, 2*pi)
    phi = np.linspace(0.0, 2.0 * np.pi, n_phi, endpoint=False)
    w_phi = (2.0 * np.pi / n_phi) * np.ones(n_phi)
    
    # 2D grid on [0, pi/2] x [0, 2*pi)
    th, ph = np.meshgrid(theta, phi, indexing='ij')
    w = np.outer(w_theta, w_phi).ravel() / np.pi
    
    x1 = (np.cos(th) * np.cos(ph)).ravel()
    x2 = (np.cos(th) * np.sin(ph)).ravel()
    s_th = np.sin(th).ravel()
    
    bx = r * x1
    dy = u * x1 + v * x2
    
    # Arguments for the kernels
    dot_12 = np.outer(x1, x1) + np.outer(x2, x2)
    arg_34 = beta * np.outer(s_th, s_th)
    
    # To prevent overflow/underflow, shift exponents using i0e(z) = exp(-z)*I_0(z)
    base_exp = np.exp(bx[:, None] + dy[None, :] + beta * dot_12 + arg_34)
    K0 = base_exp * i0e(arg_34)
    K1 = base_exp * i1e(arg_34)
    
    # Marginal densities p1(x) and p2(y) from the m=0 sector
    p1 = K0 @ w
    p2 = K0.T @ w
    
    # Symmetrized Nystrom scaling factors: w_i^{1/2} / p(x_i)^{1/2}
    scale_x = np.sqrt(w / p1)
    scale_y = np.sqrt(w / p2)
    
    # Operator matrices for m=0 and m=1 sectors
    A0 = scale_x[:, None] * K0 * scale_y[None, :]
    A1 = scale_x[:, None] * K1 * scale_y[None, :]
    
    # Singular values
    s0 = svdvals(A0)
    s1 = svdvals(A1)
    
    return max(s0[1], s1[0])

def main():
    for line in sys.stdin:
        parts = line.split()
        if len(parts) < 3:
            continue
        r, u, v = map(float, parts[:3])
        rho = compute_rho(r, u, v)
        print(f"{r:.12g} {u:.12g} {v:.12g} {rho:.12f}")

if __name__ == "__main__":
    main()
