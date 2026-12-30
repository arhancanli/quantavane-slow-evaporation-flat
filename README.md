# Slow evaporation of a black hole after a prescribed spherical collapse: approximate solutions of the semiclassical Einstein equation up to null infinity

**Arhan Canli** (Quantavane). Preprint, version 3.0, 31 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
In semiclassical gravity the metric is classical, and a quantum field acts on it through the mean value of its stress tensor. Hawking's radiation should make a black hole lose mass slowly. To compute this one usually takes the stress tensor of the field on a metric that does not change, and then lets the mass change with it. Is this step justified, with an error bound that holds while the mass really changes, at all distances from the hole, and for the natural state: the ground state of the field before a star collapses? And do the errors pile up when the mass is halved again and again?

## What was known
The physical picture and the metric are not ours. S. W. Hawking (1975) found the radiation, for a hole that forms by collapse, on a metric that does not react to it. K. Fredenhagen and R. Haag (1990) derived the late radiation from the short-distance form of the state at the horizon, again without back-reaction. J. Dimock and B. S. Kay, A. Bachelot, D. Häfner, F. Alford and others proved theorems on the state and on the radiation, on given metrics. J. M. Bardeen (1981) studied the horizon of a slowly shrinking hole. S. Massar (arXiv:gr-qc/9411039) gave the self-consistent scheme that is made rigorous here, for the vacuum before a collapse, and derived Hawking's law for the mass from it; he gives no error bounds for the stress tensor. S. Abdolrahimi, D. N. Page and C. Tzounis (arXiv:1607.05280) constructed the metric, from an approximate stress tensor and without a proved error bound; after the formation of the hole our metric is essentially theirs. B. L. Hu and A. Roura (arXiv:0708.3046) studied the fluctuations around the mean metric, which this paper does not treat. E.-A. Kontou and P. Meda (arXiv:2612.37425) solve the collapse itself with back-reaction, for a homogeneous ball and another field.

## Result
**Setting.** One free massless scalar field with minimal coupling; spherical symmetry; no rotation; no cosmological constant; Planck units.

**What is prescribed.** A smooth spherical collapse, fixed in units of its mass M: a static star that has no circular light ray and is at rest before some time; a bounded time later all its matter is inside r = 1.9 M. The matter is whatever this metric requires. The field starts in the ground state of the star.

**Theorem.** There are numbers M₁, K, C₀, the same for all collapses and all initial masses, with the following property. For every such collapse and all sufficiently large M there is a metric that is this collapse until the hole has formed. Afterwards it is regular from r = 1.9 μ (a little inside the hole) to future null infinity and equal to an outgoing Vaidya metric for r ≥ 40 μ, and its Bondi mass μ falls from M to M₁, soon after the formation of the hole exactly by

    dμ/du = − λ / μ² ,     λ = 7.44·10⁻⁵ (Hawking's number for this field).

In this state, after a transient, the semiclassical Einstein equation holds in all components up to

    K (1 + ln μ) / (μ⁴ r²)   +   C₀ / r⁴  (only for r ≥ 20 μ),

while its source has the size 2λ / (μ² r²). So the error is ruled by the mass that the hole has at this moment, however heavy it was before. The second term bounds a static tensor that carries no energy flux. For M large enough, depending on the collapse, the transient has the length M^(2+δ), for any small δ > 0; the fall of the mass takes about M³/(3λ).

**The limit M → ∞.** At a given mass μ the states after all such collapses tend to one and the same Hadamard state, that of a hole that has always been evaporating. The influence of the initial mass on the stress tensor falls like a power of it.

**Energy.** Up to each retarded time the field has carried the mean energy M − μ to infinity, with an error that stays bounded for M → ∞.

**Before and during the transient** the quantum terms are only bounded: by C M⁻⁴ (1 + ln M) while the star is at rest and while it falls, and by C M⁻² r⁻² in the transient, which is as large as the source itself. It is not shown that the metric matches them there.

**Other states.** A similar estimate holds for every Hadamard state that is regular at future null infinity on the first slice after the formation of the hole. Among metrics of this form (one slowly changing mass and a static correction) no other rate works.

## Read this before you quote the theorem
- **M₁ is not computed, and as proved it is so large that no known hole is reached.** The proof contains exponentials of numbers in the thousands. The theorem is a statement about the structure of the approximation (its errors do not pile up over any number of halvings of the mass), not about holes in nature.
- **Mean values only.** The equation contains the mean of the stress tensor, but the emission fluctuates. By estimates of J. D. Bekenstein (1984) and of B. L. Hu and A. Roura (2007) the spread of the mass between single histories is as large as the mass itself when the mass is about M^(2/3). Below that the mean metric describes no typical single history, and according to Hu and Roura not even the average of the mass over all histories follows the law above. For large M this happens far above M₁, and the limit M → ∞ at a given mass lies in this region altogether. Much earlier the recoil of the quanta spreads the position of the hole over the size of its horizon (an estimate of D. N. Page, 1980, quoted by Hu and Roura): a hole that stays at the centre exists in the mean only. This concerns versions 1.0 and 2.0 as well, which did not say it.
- **That the theorem covers almost all of the time M³/(3λ) is not new:** it already follows from version 2.0. Below M₁ nothing is shown, so nothing is said about a share of the whole existence of a hole.
- **The static remainder is not small near the hole:** in one component our bound is 33 percent of the source just outside r = 20 μ and 8 percent at 40 μ; for some components we have no number. It falls off with the distance, not with the mass.
- **This is an approximate solution with a controlled error, not an exact solution.** The equation contains fourth derivatives and has runaway solutions. We do not show that an exact solution lies near this metric, and nothing about stability.

## What else is not shown
- The collapse is prescribed, not solved. No matter model with its own equation of motion is treated. The paper has an example that satisfies the dominant energy condition: a ball of matter with tangential pressure whose support is switched off by hand.
- Before the end of the transient the local equation is not shown, as described above.
- Not covered: stars with a circular light ray (all with R ≤ 3M, and larger ones with a very dense core); a star that begins to fall infinitely slowly in the infinite past; matter or pulses of light that come in from infinity; thin shells and jumps of the density, unless they are smoothed.
- A condition on the state at infinity is needed: no steady radiation comes in from far away. Without it the statement is false.
- Nothing is said about masses below M₁, about the end of the hole, or about r < 1.9 μ after its formation.
- One scalar field only. Gravitons are left out although their effect has the same order. Light and slow rotation are treated in two other preprints, for a fixed ratio of the final to the initial mass.
- Quoted, not proved: the existence of Hadamard states and their description by wave front sets, locality and conservation of the stress tensor (theorems in print), and the change of the stress tensor under a conformal change of the metric (a formula of D. N. Page and of M. R. Brown and A. C. Ottewill, used far from the hole).

## How it works
*A few halvings of the mass.* Go back from a given moment in steps of the length μ, and compare each time with a metric that was static before, with the mass that the hole has now. Neighbouring comparison metrics differ by an amount that grows in proportion to the age of the step, divided by μ². The difference is a smooth wave, and it dies out while the waves leave to infinity and into the hole. The errors do not add up if the energy of a wave falls faster than the inverse square of the time. The usual estimates give just the inverse square; with one more step, known from the work on black hole stability, they give almost the third power, also on a metric that changes slowly.

*Any number of halvings.* A constant factor lost in each halving would give a power of M/μ in the end. To avoid this, a wave is weighed on the light cones u = const outside a sphere that shrinks with the hole. The change of the mass does not enter the identity for this integral. So from one cone to the next it can grow only by what the wave does at the inner sphere, and for an old wave this is little. Over all halvings together the integral grows at most by a factor 2.

*The collapse.* The ground state of the star is written as a fresh state, which is regular at infinity, plus a sum of smooth waves, one for each age. Each wave decays on the star, passes through the collapse in a bounded time, and decays on the hole. That waves decay on a star is proved for every spherical star without circular light rays.

## Relation to our other preprints
[quantavane-slow-evaporation](https://github.com/arhancanli/quantavane-slow-evaporation) treats a hole inside a cosmological horizon, where waves die out exponentially. [quantavane-black-holes-lose-mass](https://github.com/arhancanli/quantavane-black-holes-lose-mass) gives a lower bound for the loss of mass of almost static holes, for exact solutions and all states, if little falls in; the rate here is the bound there. [quantavane-slow-evaporation-by-light](https://github.com/arhancanli/quantavane-slow-evaporation-by-light) treats light, and [quantavane-slow-evaporation-rotating](https://github.com/arhancanli/quantavane-slow-evaporation-rotating) slow rotation, both with a fixed ratio of the masses.

The search for earlier work was limited; Section 13 of the paper says what was looked at. We make no claim of priority.

## Programs
The proofs are by hand and do not use a computer. The programs (Python 3.12) need less than three minutes each.
- `programs/identities.py` (sympy) checks formulas of the paper by exact computer algebra.
- `programs/model_exact.py` (standard library) tests in exact rational arithmetic that the metric of the example solves Einstein's equation with the stated matter.
- `programs/flux.py` (numpy) computes λ and the leading static part of the stress tensor far from the hole, in floating-point arithmetic, without error bounds.
- `programs/waves.py` (numpy) solves the wave equation up to infinity for a constant and for a falling mass, and tests the decay and the response to a small change of the mass.
- `programs/balance.py` (numpy) tests the inequality for the weighted integral on light cones while the mass falls from 6 to 1, at an artificially large rate. It also shows that the integral itself is not monotone.
- `programs/stars.py` (numpy) computes the numbers for models of stars, in floating-point arithmetic, without error bounds.

All contain controls, that is wrong statements that must fail.

    cd programs
    pip install numpy==2.5.4 sympy==1.14.0
    ./run_and_check.sh python3 identities.py
    ./run_and_check.sh python3 model_exact.py
    ./run_and_check.sh python3 flux.py
    ./run_and_check.sh python3 waves.py
    ./run_and_check.sh python3 balance.py
    ./run_and_check.sh python3 stars.py

## Versions
- 3.0 (31 December 2026): the fall of the mass down to a number that does not depend on the initial mass, with the error measured by the present mass; the limit M → ∞ (Sections 3.2, 10 and 11.3 to 11.6 of the paper); abstract, introduction and limits rewritten; the program `balance.py` added. One slip corrected in Section 5, "Reference functions": the mass has to be brought up from θ/2 to m, not down from 1 to m. This changes no statement. The theorems of version 2.0 are unchanged.
- 2.0 (30 December 2026): the collapse, for a fixed ratio θ of the final to the initial mass; new title; two programs added.
- 1.0 (30 December 2026): "Slow evaporation of a black hole in asymptotically flat space: approximate solutions of the semiclassical Einstein equation up to null infinity".

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
