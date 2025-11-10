# H_infinity Controller Synthesis (Extended S Problem)

## Project Overview

This project implements and analyzes the **$\mathcal{H}_{\infty}$ controller synthesis** procedure for a second-order system, utilizing the **Extended S Problem** framework for designing robust control systems. The system's nominal transfer function is $G(s)=\frac{s-z_{0}}{(s+7)(s+9)}$.

The primary objective was to design a robust controller that guarantees specific stability margins:
* Gain Margin (GM): **greater than $4$ dB**.
* Phase Margin (PM): **greater than $40^{\circ}$**.

Two distinct cases for the zero $z_0$ were analyzed:
1.  **Case A**: Minimum Phase Zero, $z_0 = -2$.
2.  **Case B**: Non-Minimum Phase Zero, $z_0 = 8$.

---

## Methodology

The synthesis procedure utilizes the generalized control problem (GCP) framework, minimizing the $\mathcal{H}_{\infty}$ norm of the cost function:

$$
J(K)=||\begin{bmatrix} W_S(s)S(s) \\ W_U(s)K(s)S(s) \\ W_T(s)T(s) \end{bmatrix}||_{\infty} < \gamma
$$

### Key Steps Implemented:

1.  **Weighting Function Definition**: Weights $W_S$, $W_U$, and $W_T$ were defined based on design specifications ($M_S=1.5$, $M_T=2$, $A=0.02$, $B=0.7$). The desired bandwidth $\omega_{3dB}$ was set to $7$ rad/s for Case A and $2.5$ rad/s for Case B (due to the non-minimum phase zero constraint).
2.  **Generalized Control Problem (GCP)**: The system was transformed into the GCP structure $P(s)$ and converted to its minimal state-space realization.
3.  **Condition Verification**: All $\mathcal{H}_{\infty}$ synthesis conditions were checked and satisfied for both cases.
4.  **Riccati Algorithm Implementation**: The controller $K_c(s)$ was synthesized by solving two coupled continuous-time Algebraic Riccati Equations (CARE) and checking the spectral radius condition $\rho(X_{\infty}Y_{\infty})<\gamma^2$. A custom function, `sqrtm_eig`, was implemented for matrix square root calculation.
5.  **Final Controller**: The final controller $K(s)$ was formed as an LFT of $K_c$ and a stable filter $Q(s) = \frac{1}{s+3}$.

---

## Results and Findings

* **Case A ($z_0=-2$)**: The manual implementation successfully found an acceptable $\gamma$ value. The resulting controller provided satisfactory stability margins. The phase margin for the custom controller was $125.57^{\circ}$ and for the `hinfsyn` controller was $116.21^{\circ}$.
* **Case B ($z_0=8$)**: The non-minimum phase zero and numerical limitations in the custom CARE solver led to the **failure of the manual implementation** to meet stability conditions, resulting in an unstable closed-loop system.
* **Comparison with hinfsyn**: The built-in `hinfsyn` function successfully yielded stable controllers for both cases, satisfying all robustness requirements. For Case B, `hinfsyn` achieved a Gain Margin of $17.34$ dB and a Phase Margin of $99.70^{\circ}$.

### Conclusion

The project confirmed the effectiveness of the $\mathcal{H}_{\infty}$ method and the Extended S Problem for robust control design. The numerical instability encountered in the custom implementation (especially for Case B) underscores the necessity of using specialized, numerically stable algorithms for solving the Riccati equations in control theory.

---

## Repository Contents

* `Sprawozdanie_Hinf.pdf`: Full project report and analysis (in Polish).
* `Hinfinity_1.m`: MATLAB code for **Case A** ($z_0=-2$).
* `Hinfinity_2.m`: MATLAB code for **Case B** ($z_0=8$).
