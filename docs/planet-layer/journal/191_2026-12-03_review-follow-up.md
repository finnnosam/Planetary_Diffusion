### Astra's review of pass 135 (`d2938f0`), 3 Dec: the erosion comparison depends on its weights

Not a pass. Records Astra's review, the check of its numbers, and what goes to the independent review.

#### 1. What Astra found

- **Agreed:** keep local Airy off. Pass 135's height answer stands: ordinary-crust interiors carried about 123 m of
  the 155 m rise. Their 157 m rise above sea is 104 m of sea falling and 53 m of surface rising on the datum, with
  their crust unchanged. The erosion–sediment–sea-level route is more persuasive than changing the support under
  ordinary crust.
- **Correction:** journal 190's B call, "both too slow" (B4), is too broad to design an arm from. The Earth sample's
  area weight is 76.6% in basins centred at or above 3 km, while only about 6% of the control's young-orogen area is
  that high. Giving each seed's four band rates the sample's weights makes the six-seed means 1,016 m/Myr (control)
  and 93 (local Airy) against the sample's 305: the control crosses from below Earth to above it. Astra notes this
  uses centre heights and does not give a globally representative rate either.
- **Asked for pass 136 (before any slope exponent or arm):** does the current plate-stage kernel still erode too
  slowly in low belts and too fast in high belts when it is evaluated over the same OCTOPUS basin footprints?
  - Reuse the existing polygon sampler.
  - Apply the kernel the plate default uses now: the column-aware `_erode_column` (`surface.py:129`), not the older
    `surface_step` call in `scripts/erosion_law_check.py`.
  - Keep gross removal apart from the net sediment loss at the end of a model step (pass 135's `replay.py` added
    crust cut and the sediment's net change within the step).
  - If the reversal survives those checks, the next question is how erosion depends on slope and relief at 46 km. If
    it largely disappears, the next lead is how much steep, high terrain the simulated belts contain.
- Astra asks for the erosion question to go into the independent review now, in a fresh context.

#### 2. Checks of Astra's numbers (`precheck-p135-p4/read_rates.py`'s functions; printed in the session)

- Reproduced exactly. The sample's area weights by centre height (0–1, 1–2, 2–3, ≥ 3 km) are 0.074 / 0.118 / 0.042 /
  0.766, and they give 1,016 m/Myr for the control (by seed 1,101, 720, 939, 1,236, 819, 1,278) and 93 for the arm.
- Beside it, the other natural weighting: **Earth's own orogen land** (Bird's orogens on ETOPO land, ice regions out,
  22.4 Mkm² on n = 217) lies 0.458 / 0.295 / 0.094 / 0.153 in the four bands. The planet's young orogen has 0.06 of
  its area above 3 km (control) against Earth's 0.153. With Earth's area shares:
  - Earth's band rates give 271 m/Myr;
  - the control gives **261** (206 … 317 by seed);
  - local Airy gives **58** (53 … 64).
- So three weightings give three readings of the control: 145 (its own areas: too slow), 261 (Earth's areas: as
  Earth's), 1,016 (the basins' weights: too fast). Local Airy is too slow under all three (52, 58, 93). These are
  post hoc readings and decide nothing.
- What survives every weighting is the shape: within each height band the control erodes at a quarter to a third of
  Earth's basins below 3 km and four times above. It also has less high ground than Earth's orogens. Whether the
  shape survives the right kernel and the same footprints is Astra's pass 136 question.

#### 3. Correction to journal 190

Journal 190 §3's call B4 was computed as its rule said, but its reading for design is withdrawn. The control's belt
rate is not shown to be too slow: that depends on how heights are weighted. Local Airy's belts erode too slowly on
every weighting tried. §4's "the erosion side comes first" stands only as a question: the kernel's form by height
(pass 136) or the amount of high terrain in the belts, whichever survives Astra's checks.

#### 4. Next

The independent review comes next, with Astra's erosion question as its focus. The user asked (3 Dec) that it not
run inside the working session: it runs in a fresh chat. A subagent started here was stopped before it wrote anything. No arm is built until the review and pass 136's
comparison are read.
