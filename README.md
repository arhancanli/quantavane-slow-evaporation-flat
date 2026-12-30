# Slow evaporation of a black hole after a prescribed spherical collapse: approximate solutions of the semiclassical Einstein equation up to null infinity

**Arhan Canli** (Quantavane). Preprint, version 2.0, 30 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
In semiclassical gravity the metric is classical, and a quantum field acts on it through the mean value of its stress tensor. Hawking's radiation should make a black hole lose mass slowly. To compute this one usually takes the stress tensor of the field on a metric that does not change, and then lets the mass change with it. Is this step justified, with an error bound that holds during the long time in which the mass really changes, at all distances from the hole, and for the natural state: the ground state of the field before a star collapses?

## What was known
The physical picture and the metric are not ours. S. W. Hawking (1975) found the radiation, for a hole that forms by collapse, on a metric that does not react to it. K. Fredenhagen and R. Haag (1990) derived the late radiation from the short-distance form of the state at the horizon, again without back-reaction. J. Dimock and B. S. Kay, A. Bachelot, D. Häfner, F. Alford and others proved theorems on the state and on the radiation, on given metrics. J. M. Bardeen (1981) studied the horizon of a slowly shrinking hole. S. Massar (arXiv:gr-qc/9411039) gave the self-consistent scheme that is made rigorous here, for the vacuum before a collapse, and derived Hawking's law for the mass from it; he gives no error bounds for the stress tensor. S. Abdolrahimi, D. N. Page and C. Tzounis (arXiv:1607.05280) constructed the metric, from an approximate stress tensor and without a proved error bound; after the formation of the hole our metric is essentially theirs. E.-A. Kontou and P. Meda (arXiv:2612.37425) solve the collapse itself with back-reaction, for a homogeneous ball and another field.

## Result
**Setting.** One free massless scalar field with minimal coupling; spherical symmetry; no rotation; no cosmological constant; Planck units.

**What is prescribed.** A smooth spherical collapse, fixed in units of its mass M: a static star that has no circular light ray and is at rest before some time; a bounded time later all its matter is inside r = 1.9 M. The matter is whatever this metric requires. The field starts in the ground state of the star.

**Theorem.** For 0 < θ < 1 and all sufficiently large M there is a metric that is this collapse until the hole has formed. Afterwards it is regular from r = 1.9 μ (a little inside the hole) to future null infinity and equal to an outgoing Vaidya metric for r ≥ 40 M, and its Bondi mass μ falls from M to θM, soon after the formation of the hole exactly by

    dμ/du = − λ / μ² ,     λ = 7.44·10⁻⁵ (Hawking's number for this field).

In this state, after a transient, the semiclassical Einstein equation holds in all components up to

    K (1 + ln M) / M⁶ · (M/r)²   +   C₀ / M⁴ · (M/r)⁴  (only for r ≥ 20 M),

while its source has the size 1/M⁴ · (M/r)². The second term bounds a static tensor that carries no energy flux. The fall takes the time (1 − θ³) M³/(3λ). For M large enough, depending on the collapse, the transient has the length M^(2+δ), for any small δ > 0.

**Before and during the transient** the quantum terms are only bounded: by C M⁻⁴ (1 + ln M) while the star is at rest and while it falls, and by C M⁻⁴ (M/r)² in the transient, which is as large as the source itself. It is not shown that the metric matches them there. The total energy comes out right at all times: up to each retarded time the field has carried the energy M − μ to infinity, with an error of order (1 + ln M)/M.

**Other states.** The same estimate holds for every Hadamard state that is regular at future null infinity on the first slice after the formation of the hole. Among metrics of this form (one slowly changing mass and a static correction) no other rate works.

**An example** of a prescribed collapse that satisfies the dominant energy condition is a ball of matter with tangential pressure whose support is switched off by hand.

## What is not shown
- **This is an approximate solution with a controlled error, not an exact solution.** The equation contains fourth derivatives and has runaway solutions. We do not show that an exact solution lies near this metric, and nothing about stability.
- **The collapse is prescribed, not solved.** No matter model with its own equation of motion is treated.
- **Before the end of the transient the local equation is not shown**, as described above.
- Not covered: stars with a circular light ray (all with R ≤ 3M, and larger ones with a very dense core); a star that begins to fall infinitely slowly in the infinite past; matter or pulses of light that come in from infinity; thin shells and jumps of the density, unless they are smoothed.
- A condition on the state at infinity is needed: no steady radiation comes in from far away. Without it the statement is false.
- θ is fixed. The theorem says nothing about the end of the hole, and nothing about r < 1.9 μ after its formation. As obtained here the constants blow up for θ → 0.
- The constants are not computed; the smallest allowed M is astronomically large. For no star and no hole in nature do we show that it is large enough. The numbers for models of the Sun, of white dwarfs and of neutron stars in the paper concern one hypothesis only, the absence of circular light rays.
- One scalar field only. Gravitons are left out although their effect has the same order. Light and rotation are not treated.
- Quoted, not proved: the existence of Hadamard states and their description by wave front sets, locality and conservation of the stress tensor (theorems in print), and the change of the stress tensor under a conformal change of the metric (a formula of D. N. Page and of M. R. Brown and A. C. Ottewill, used far from the hole).

## How it works
Go back from a given moment in steps of the length M, and compare each time with a metric that was static before, with the mass that the hole has now. Neighbouring comparison metrics differ by an amount that grows in proportion to the age of the step, divided by M². The difference is a smooth wave, and it dies out while the waves leave to infinity and into the hole. The errors do not add up if the energy of a wave falls faster than the inverse square of the time. The usual estimates give just the inverse square; with one more step, known from the work on black hole stability, they give almost the third power, also on a metric that changes slowly.

For the collapse, the ground state of the star is written as a fresh state, which is regular at infinity, plus a sum of smooth waves, one for each age. Each wave decays on the star, passes through the collapse in a bounded time, and decays on the hole. That waves decay on a star is proved for every spherical star without circular light rays: with a multiplier for large angular momenta, and with an exact formula for the finitely many small ones.

## Relation to our other preprints
[quantavane-slow-evaporation](https://github.com/arhancanli/quantavane-slow-evaporation) treats a hole inside a cosmological horizon, where waves die out exponentially; the present case was open there. [quantavane-black-holes-lose-mass](https://github.com/arhancanli/quantavane-black-holes-lose-mass) gives a lower bound for the loss of mass of almost static holes, for exact solutions and all states, if little falls in. The two agree: the rate here is the bound there, and what falls in is smaller than what goes out by a factor of order (M/r)².

The search for earlier work was limited; Section 12 of the paper says what was looked at. We make no claim of priority.

## Programs
The proofs are by hand and do not use a computer. The programs (Python 3.12) need less than two minutes each.
- `programs/identities.py` (sympy) checks formulas of the paper by exact computer algebra.
- `programs/model_exact.py` (standard library) tests in exact rational arithmetic that the metric of the example solves Einstein's equation with the stated matter.
- `programs/flux.py` (numpy) computes λ and the leading static part of the stress tensor far from the hole, in floating-point arithmetic, without error bounds.
- `programs/waves.py` (numpy) solves the wave equation up to infinity for a constant and for a falling mass, and tests the decay and the response to a small change of the mass.
- `programs/stars.py` (numpy) computes the numbers for models of stars, in floating-point arithmetic, without error bounds.

All contain controls, that is wrong statements that must fail.

    cd programs
    pip install numpy==2.5.4 sympy==1.14.0
    ./run_and_check.sh python3 identities.py
    ./run_and_check.sh python3 model_exact.py
    ./run_and_check.sh python3 flux.py
    ./run_and_check.sh python3 waves.py
    ./run_and_check.sh python3 stars.py

## Versions
- 2.0 (30 December 2026): the collapse (Sections 3.1 and 9 of the paper), new title, introduction and limits rewritten, two programs added. The theorems of version 1.0 are unchanged.
- 1.0 (30 December 2026): "Slow evaporation of a black hole in asymptotically flat space: approximate solutions of the semiclassical Einstein equation up to null infinity".

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
