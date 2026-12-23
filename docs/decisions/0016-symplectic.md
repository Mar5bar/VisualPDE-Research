# 0016: A symplectic method for models that conserve energy

**Status:** accepted (23 December 2026)

## Context

The proposal lists symplectic integrators for hyperbolic and Hamiltonian systems. Such a model has a conserved quantity, such as a wave's energy or the total probability in Schrödinger's equation. `RK45`, `BDF` and `ETDRK4` conserve it only as well as their tolerances ask, and the error builds up steadily over a long run. A symplectic method's error in it stays bounded instead.

The explicit symplectic methods need a *separable* model: its species split into two groups, and the rate of change of each group depends only on the other. The wave equation $u_t = v$, $v_t = D \nabla^2 u$ is one. Any damping, or diffusion of a species by itself, breaks this.

**Few presets qualify.** Of the 232:

- 6 do as they stand: three 1D Schrödinger models, two 1D wave equations, and `waveEquationICs`.
- 11 more do once a damping coefficient is set to zero: the 2D wave and Schrödinger models, the beam and plate equations, and the linear shallow water equations in 1D. The website adds most of this damping to keep its own time stepping stable.

The nonlinear Schrödinger equation conserves energy but isn't separable, so it would need a different method.

**The gain is real, but only in long runs.** These compare `RK45` with the fourth-order method of Blanes and Moan (2002), which evaluates each group's rate six times a step. An evaluation is one of the whole right-hand side. The wave has 200 points and an exact solution. The Schrödinger model is `quantumTunneling`, compared with a matrix exponential.

| Model | Method | Evaluations | Change in conserved quantity | Largest error |
| --- | --- | --- | --- | --- |
| Wave, $t = 5000$ | `RK45`, relative tolerance $10^{-6}$ | 268,000 | $10^{-4}$ | $4 \times 10^{-5}$ |
| | Blanes–Moan | 160,000 | $8 \times 10^{-8}$ | $4 \times 10^{-5}$ |
| Schrödinger, $t = 200$ | `RK45`, relative tolerance $10^{-8}$ | 253,000 | $4 \times 10^{-6}$ | $2 \times 10^{-6}$ |
| | Blanes–Moan | 181,000 | $2 \times 10^{-9}$ | $6 \times 10^{-6}$ |

So for similar accuracy it does somewhat less work, and conserves the quantity over 1000 times better. The second-order Störmer–Verlet method also keeps the change bounded, but was much less accurate for the same work.

## Decision

- Add one method, `symplectic`, in both backends: Blanes and Moan's, with a fixed time step.
- Refuse a model that isn't separable, naming the species, and its diffusion if it has any ("$u$, which diffuses with coefficient $C$"). Whether one species drives another is found by changing it, at three states and times, and seeing whether the other's rate changes. So a coefficient that is zero counts as absent, and both backends decide in the same way.
- Divide the time between outputs into equal steps of at most the time step, as the method's guarantee needs steps of one length.
- Unless the user gives a time step, choose the time in which the fastest oscillation of the linearised model turns by one radian, about a third of the largest step known to be stable. The website's time step isn't used. The check of the error in time (ADR 0015) then works as for the other fixed-step methods, with $p = 4$.
- The hub offers the method only for models that qualify, and suggests plotting the conserved quantity over time.

A dependence that appears only far from the initial state, such as a switch at a large value, could be missed. The method would then lose accuracy, which the check of the error in time would show.

## Alternatives

- **Leave it out.** `RK45` with a relative tolerance of $10^{-8}$ conserves well enough for most runs, and the viewer can already plot an energy over time.
- **Implicit midpoint.** It suits any Hamiltonian model, separable or not, and allows larger steps. But it is second order, and must solve a system of equations at every step.
- **Treat damping separately.** Alternating the damping with the symplectic step would admit the 11 damped presets unchanged. But their energy decays anyway, so there is less to gain.
