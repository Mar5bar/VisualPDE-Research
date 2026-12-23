# 0010: Algebraic species, masks and mixed periodicity

**Status:** accepted (23 December 2026)

## Context

The spec defines algebraic species, masked domains and boundary conditions per species, but both backends refused problems that used them, or in which species disagreed on whether an axis is periodic. That excluded 47 of the 126 portable fixtures.

## Decision

**Algebraic species are eliminated.** They have no unknowns. Each evaluation of the right-hand side computes them from the dynamic species, in an order in which each uses only those before it, so the system stays an ODE that every integrator can solve. A cycle is an error, as in the browser. Their initial conditions are ignored, as their equations already fix them at the start time. A dynamic species' Dirichlet value can't use an algebraic species.

**A mask selects nodes.** A node is inside where the indicator is positive, and the domain's boundary is the resulting staircase.

- *Dirichlet:* nodes outside take the boundary value, which must be the same on every side.
- *Neumann and Robin:* a face between a node inside and one outside is a boundary with the outward normal along the axis, and takes the condition of the side it faces (a face to the right takes `right`). The ghost outside is the mirror image, as at the ends of a box. A node with both neighbours outside is a cell of width $h$ with a flux through each face.
- The field outside is zero for these species. Diffusion coefficients aren't read outside, where the species they depend on may mean nothing.
- The box's own ends keep their conditions on the vertex grid. On the web grid the outermost nodes are outside, as in the browser.

The mask is evaluated once, so its indicator may use only the coordinates, the constants, and species that never change (zero reaction and no diffusion), which is how the browser represents a drawn domain. A periodic species on a masked domain is refused. ADR 0011 adds masks that change in time.

**Each species has its own periodicity.** On the web grid, an axis has the duplicate end node (ADR 0007) only if every species is periodic there; otherwise a periodic species wraps from the last node to the first. On the vertex grid the ends of an axis are one period apart, so a periodic species always repeats its first node at the last. The other species may differ between those two nodes, so the periodic species' rate there is the mean of its rates at both. An algebraic species keeps its own value at each.

## Rationale

- Elimination needs no DAE solver, which SciPy lacks, and works with explicit methods.
- Averaging the two copies keeps second-order accuracy when the forcing jumps where the ends join. Using one copy would be first order.
- The staircase matches the browser and needs only the box's stencils. It places the boundary to within a grid step, so convergence is generally first order; a smooth boundary needs another discretisation, such as finite elements.

## Consequences

- 121 of the 126 portable fixtures run. `docs/known-gaps.md` lists the rest.
- The browser updates algebraic species at the end of each step, from the state before it, so there they lag by one step. The backends don't reproduce that, and differ from the browser by $O(\Delta t)$ in such problems.
- The browser looks for the mask $1.25h$ away from a node rather than at its neighbour, so a few nodes on the edge of a mask can be treated differently.
- Eliminating algebraic species widens the Jacobian's stencil, for example to a biharmonic one, which makes BDF's factorisations dearer.
