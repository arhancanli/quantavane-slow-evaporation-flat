# Slow evaporation of a black hole in asymptotically flat space: approximate solutions of the semiclassical Einstein equation up to null infinity

**Arhan Canli** (Quantavane). Preprint, version 1.0, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
In semiclassical gravity the metric is classical, and a quantum field acts on it through the mean value of its stress tensor. Hawking's radiation should make a black hole lose mass slowly. To compute this one usually takes the stress tensor of the field on a metric that does not change, and then lets the mass change with it. Is this step justified, with an error bound that holds during the long time in which the mass really changes, and at all distances from the hole?

## What was known
The physical picture and the metric are not ours. S. W. Hawking (1975) found the radiation, J. M. Bardeen (1981) studied the horizon of a slowly shrinking hole. R. Balbinot (1984) found, by his abstract, a solution of the equations with back-reaction that reproduces Hawking's rate. S. Massar (arXiv:gr-qc/9411039) gave the self-consistent scheme that is made rigorous here, and derived Hawking's law for the mass from it; he gives no error bounds for the stress tensor. S. Abdolrahimi, D. N. Page and C. Tzounis (arXiv:1607.05280) constructed the metric, from an approximate stress tensor and without a proved error bound; our metric is essentially theirs. A. del Río and F. J. Marañón-González (arXiv:2607.11737) found a solution to first order in ħ in closed form, for tensors with a free function that stands for the state.

## Result
**Setting.** One free massless scalar field with minimal coupling; spherical symmetry; no cosmological constant; Planck units.

**Theorem.** For 0 < θ < 1 and all sufficiently large M there is a metric, regular from r = 1.9 μ (a little inside the hole) to future null infinity and equal to an outgoing Vaidya metric for r ≥ 40 M, whose Bondi mass μ falls from M to θM exactly by

    dμ/du = − λ / μ² ,     λ = 7.44·10⁻⁵ (Hawking's number for this field),

such that for every Hadamard state of the field that is regular at future null infinity on the first slice (such states exist), after a transient, the semiclassical Einstein equation holds in all components up to

    K (1 + ln M) / M⁶ · (M/r)²   +   C₀ / M⁴ · (M/r)⁴  (only for r ≥ 20 M),

while its source has the size 1/M⁴ · (M/r)². The second term bounds a static tensor that carries no energy flux. The fall takes the time (1 − θ³) M³/(3λ). The transient has the length M^(2+δ), for any δ > 0, if the size of the state at the start is bounded. Among metrics of this form (one slowly changing mass and a static correction) no other rate works.

The main step is an adiabatic theorem: the stress tensor follows the stationary state of the momentary metric, uniformly over a time of order M³, up to null infinity, and with all angular momenta.

## What is not shown
- **This is an approximate solution with a controlled error, not an exact solution.** The equation contains fourth derivatives and has runaway solutions. We do not show that an exact solution lies near this metric, and nothing about stability.
- **A condition on the state at infinity is needed**: no steady radiation comes in from far away. Without it the statement is false.
- **The state after a collapse is not shown to satisfy this condition.** So this is not a theorem about holes that form by collapse.
- θ is fixed. The theorem says nothing about the end of the hole. As obtained here the constants blow up for θ → 0.
- The constants K, C₀, M₀ are not computed; M₀ is astronomically large. For no hole in nature do we show that it is large enough.
- One scalar field only. Gravitons are left out although their effect has the same order. Light and rotation are not treated. The transient at the start is not covered.
- Quoted, not proved: the existence of Hadamard states and their description by wave front sets, locality and conservation of the stress tensor (theorems in print), and the change of the stress tensor under a conformal change of the metric (a formula of D. N. Page and of M. R. Brown and A. C. Ottewill, used far from the hole).

## How it works
Go back from a given moment in steps of the length M, and compare each time with a metric that was static before, with the mass that the hole has now. Neighbouring comparison metrics differ by an amount that grows in proportion to the age of the step, divided by M². The difference is a smooth wave, and it dies out while the waves leave to infinity and into the hole. The errors do not add up if the energy of a wave falls faster than the inverse square of the time. The usual estimates give just the inverse square; with one more step, known from the work on black hole stability, they give almost the third power, also on a metric that changes slowly. We do not expect the stationary state to be smooth at null infinity, but a change of the mass enters there with a factor 1/r³, so the response is smoother than the wave itself.

## Relation to our other preprints
[quantavane-slow-evaporation](https://github.com/arhancanli/quantavane-slow-evaporation) treats a hole inside a cosmological horizon, where waves die out exponentially; the present case was open there. [quantavane-black-holes-lose-mass](https://github.com/arhancanli/quantavane-black-holes-lose-mass) gives a lower bound for the loss of mass of almost static holes, for exact solutions and all states, if little falls in. The two agree: the rate here is the bound there, and what falls in is smaller than what goes out by a factor of order (M/r)².

The search for earlier work was limited; Section 11 of the paper says what was looked at. We make no claim of priority.

## Programs
The proofs are by hand and do not use a computer. The programs (Python 3.12) need less than two minutes each.
- `programs/identities.py` (sympy) checks formulas of the paper by exact computer algebra.
- `programs/flux.py` (numpy) computes λ and the leading static part of the stress tensor far from the hole, in floating-point arithmetic, without error bounds.
- `programs/waves.py` (numpy) solves the wave equation up to infinity for a constant and for a falling mass, and tests the decay and the response to a small change of the mass.

All contain controls, that is wrong statements that must fail.

    cd programs
    pip install numpy==2.5.4 sympy==1.14.0
    ./run_and_check.sh python3 identities.py
    ./run_and_check.sh python3 flux.py
    ./run_and_check.sh python3 waves.py

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
