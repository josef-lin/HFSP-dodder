# Plan: make the moving-boundary problem the a → 0 limit of the tip-growth model

> **Status (2026-12-02): implemented, then superseded.** The original moving-boundary section was removed: the a → 0 section now defines the moving-boundary model. C_crit was removed from Model 2. Simulations use D = 100 and T = 300; the convergence study uses T = 100.

Target system (derived in `main.tex`, section "The Limit of a Vanishing Growth Region"):

- Bulk:  C_t + L' C_x = D C_xx on 0 < x < L(t). Material translates rigidly at speed L' (no uniform stretching, no dilution term).
- Tip (x = 0):  D C_x = f(C)(k_γ C + k_c). This is the notes' −D ∂_s C(0,t) = −R(0,t) with the corrected sign on k_γ C. The k_γ C f(C) term equals L' C.
- Base (x = L):  D C_x = J_R (Model 1) or 0 (Model 2).
- Growth:  L' = k_γ f(C_tip), times H(C_tip − C_crit) for Model 2.
- Parameters: k_γ and k_c are rates per growth region (the notes' G_a = (1/a)…). They correspond to a·k_γ and a·k_c of the finite-a model, so the table values give 0.2 and 0.5.

Computational form (ξ = x/L, state q = L c), conservative:

    q_t + ∂_ξ F = 0,   F = L'(1−ξ) c − (D/L) c_ξ,
    F(0) = −k_c f(c_1),   F(1) = −J_R (or 0).

## A. LaTeX (`main.tex`, section "1-D Model -- Moving Boundary Growth Model")

1. **Velocity field.** Replace the assumption v = s L' (linear) with rigid translation v = L' for x > 0. Justify it by citing the a → 0 section: there is no stretching outside the tip.
2. **Bulk equation.** Replace `c_t + (L'/L) c = D/L² c_ss` with `c_t + (L'/L)(1−s) c_s = D/L² c_ss`, plus the conservative form. Remove the sentence explaining the dilution term.
3. **Tip boundary condition.** Change it to `(D/L) c_s(0,t) = f(c(0,t)) (k_γ c(0,t) + k_c)`. Add the interpretation: removal plus filling of new tissue.
4. **Base boundary condition.** Add the Model 1 / Model 2 split (J_R or 0) so that both tip-growth variants have a limit counterpart. Add the C_crit switch on L' for Model 2.
5. **Rename "uptake" to "removal"** in the "Calcium Uptake at the Growing Tip" subsection. With D C_x(0) > 0, calcium leaves through the tip, which matches k_c removal in the tip model.
6. **Parameters.** Rename v_max to k_γ and k_tip to k_c (rates per growth region), and state how they relate to the finite-a constants.
7. **Numerical methods subsection.** Rewrite the moving-boundary discretisation as a finite-volume scheme for q = L c:
   - Face fluxes: F_{i+1/2} = L'(1−ξ_{i+1/2}) c_upwind − (D/L)(c_{i+1}−c_i)/Δξ.
   - Boundary fluxes F_{1/2} = −k_c f(c_1) and F_{N+1/2} = −J_R.
   - Half cells at the ends, matching `tipGrowth1d.m`.
   - State vector [q_1..q_N, L] with N+1 ODEs.

   Note that the cell Péclet number L'Δx/D ≈ 0.1, so central differences would also work, but upwinding is safe.
8. **Results.** Re-label Model 3 as "a → 0 limit". Add a figure comparing Model 1/2 at a = 10, 5, 2.5, 1.25 against the limit (L(t), C_tip(t), total calcium).
9. **Fix eq. (19) in Section 1** (needed for consistency with the a → 0 section):
   - Either keep ∂_t(γC) on the left and drop the k_γ C term, or put γ ∂_t C|_{S0} on the left with −γ f(C)(k_γ C + k_c) χ.
   - The current +k_γ C source does not conserve calcium, and `tipGrowth1d.m` already uses the conserving form.
   - Eqs. (10) and (16)–(18) also mix ∂_t|_s and ∂_t|_{S0}; eq. (10) needs ∂_s(vC).

## B. MATLAB (`tipBoundaryCode1d.m`)

1. **Parameters.** Add `model` (1/2), `JR` and `Ccrit`. Replace `vmax`/`ktip` with `kgamma_tip = a*kgamma` and `kc_tip = a*kc` taken from the tip model's values (0.2 and 0.5). The current `vmax = 0.02` does not match.
2. **State.** Change it to y = [q; L] with q = L*c. Recover c = q/L.
3. **RHS (`moving_boundary_model`).**
   - `ftip = f(c(1))` and `Ldot = kgamma_tip*ftip*(model==1 || c(1)>Ccrit)`.
   - Faces: `xi_f = (xi(1:N-1)+xi(2:N))/2`. Advective flux `Ldot*(1-xi_f).*c(1:N-1)` (upwind: the flow goes from tip to base, so use the left node). Diffusive flux `-(D/L)*diff(c)/dxi`.
   - Boundary fluxes: `F0 = -kc_tip*ftip`, `F1 = -JR*(model==1)`.
   - `q_t = -diff([F0; Finternal; F1])./cellWidths`, with half-width end cells as in `tipGrowth1d.m`.
   - Return `[q_t; Ldot]`.
4. **Post-processing.** Compute `TotalCalcium = L*trapz(xi,c)`. Plot `x = xi*L` and distance from the base `L − x`. The bulk material frame is better for comparing with the tip model.
5. **Checks.**
   - Calcium balance: d/dt total calcium = J_R − k_c f(C_tip) to solver tolerance. Plot the residual.
   - Model 2 with k_c = 0: total calcium stays constant.

## C. Convergence study (new script, e.g. `compareLimit.m`)

1. Refactor `tipGrowth1d.m` and `tipBoundaryCode1d.m` into functions that return (t, L, C_tip, total calcium, profiles).
2. For a = 10, 5, 2.5, 1.25, 0.625:
   - Set k_γ = 0.2/a and k_c = 0.5/a.
   - Refine N so the growth region always spans at least about 10 reference cells.
   - Run the tip model.
3. Run the limit model once.
4. Plot L(t), C_tip(t) and total calcium for each a against the limit. Plot the error at T_final against a on a log scale; expect O(a) convergence.

## Open questions

- Confirm the sign correction to eq. (19) and the tip condition.
- Should the original stretching-based moving-boundary model be kept as a separate case ("distributed growth")? It is a legitimate model, just not the a → 0 limit.
