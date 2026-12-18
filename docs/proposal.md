# Project summary (from the grant proposal)

This is a digest of the funded proposal. The full PDF is kept locally, outside version control.

## Vision

[VisualPDE.com](https://visualpde.com) makes PDE simulation immediate and accessible: real-time, in the browser, on almost any device. It has over 80,000 users, has been cited in more than 35 papers, and is used as the primary numerical tool in several of them. That speed comes from sacrifices:
- single-precision WebGL textures;
- explicit timestepping only, on the GPU, with no general linear algebra;
- finite differences only;
- conditional stability;
- no performant way to save solution data, so parameter sweeps and convergence tests are out of reach.

**VisualPDE Research** bridges the gap between rapid prototyping and robust numerical computing. A user builds a model on the website and then, at the click of a button, downloads a configuration and code (MATLAB, Python, later Julia) for research-grade analysis: convergence tests, parameter sweeps, sensitivity analysis and 3D domains. Throughout, the tool **teaches numerical analysis** in the context of the user's own model: convergence, stability and the choice of method. It complements existing frameworks rather than competing with them, and can call into them.

## Work packages

### WP1 (5 months): core solver framework and web API for reaction–cross-diffusion systems
- Reaction–cross-diffusion systems on rectangular domains, implemented **simultaneously in MATLAB** (supported by MathWorks) **and Python**.
- Finite-difference spatial discretisation, mirroring VisualPDE, combined with the built-in ODE integrators of each language.
- **The web's explicit schemes are reimplemented** to allow direct comparison with the browser.
- Automated **convergence checks** that need minimal configuration.
- Modular by design, so that experts can add methods.
- **Web export** from VisualPDE: a user downloads the configuration and code for the current model.
- Focus groups with users to refine the user experience.

### WP2 (5 months): complex geometries, varied model types and sensitivity analysis
- Differential-algebraic systems and higher-order spatial operators, reaching and then exceeding parity with the website.
- Non-rectangular geometries through lattice masking, within the method-of-lines finite-difference framework.
- Interfaces to finite element packages (Firedrake, NGSolve). These also enable robust solution of conservative systems, such as solitons and quantum mechanics.
- A simple interface for sensitivity analysis and parameter sweeps, using existing libraries for eFAST and Sobol indices.

### WP3 (2 months + follow-on): specialised solvers and a port to Julia
- Spectral and pseudospectral methods on rectangles.
- Symplectic integrators for hyperbolic and Hamiltonian systems.
- Exponential integrators for stiff reaction–diffusion systems.
- A port of the core to Julia, with future scope for parallel computing.

## Beyond the proposal: the hub

On top of the work packages, users get a **local web hub** (ADR 0006): one interface, styled like VisualPDE, for every backend. It lets them edit the model (a parameter GUI and MathJax-typeset equations), run it on Python, MATLAB or Julia, watch progress, view images and animations, and read integrated help, including how to set up each backend. Setup must work on many operating systems and old machines, so the hub is installed with uv and finds executables itself. A graphical editor for domains and boundary conditions is a stretch goal.

It is built in thin slices alongside the WP1 solvers, with minimal Python and MATLAB solvers developed together so that they can be tested against each other from the start:

1. Minimal solvers in both languages (1D/2D boxes, finite differences, built-in ODE integrators).
2. The run directory (ADR 0005) and a command-line entry point in both, with a cross-backend comparison test.
3. The hub skeleton: server, runs, backend discovery, progress and the result viewer.
4. The configuration editor: parameters, expressions, and initial and boundary conditions, with the problem's structure fixed. Editing a run opens a copy, and starting it makes a new run, so each result keeps the spec that produced it.
5. The launcher scripts and the help pages.
6. The website's export button, with a handoff to a running hub.
7. Growth: the web's explicit schemes, convergence tests, more spec features, sweeps, Julia, the domain editor, and **structural editing** in the hub (adding, removing and renaming species and parameters, and changing the domain and its dimension).

## Design principles to keep in view

1. **Accessibility first.** The on-ramp from the website must be one click, with sensible defaults.
2. **Teach as you go.** Surface convergence, stability and the choice of method to the user, rather than hiding them.
3. **One problem description, many backends.** Share the architecture and documentation across languages.
4. **Modular and extensible.** Experts should be able to plug in new methods.
5. **Open science.** Readers and reviewers should be able to reproduce and interrogate published simulations.

## Outputs

- Open-source software, to be published in JOSS or SIAM Review.
- Talks at national conferences, such as BAMC.
- Scalability testing on UCL and Durham infrastructure.
