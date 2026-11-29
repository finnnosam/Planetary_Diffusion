# Pass 116: the late crust loss booked by interval, and a 1 Gyr diagnostic run (rule written 28 Nov before any reading)

Asked by the user on 28 Nov ("Yes, do both"), after a comment asking how the planet would look at 1 Gyr or 2.7 Gyr. A
diagnostic: nothing is adopted, nothing is scored against Earth's terrain, and the run is never pooled with sweeps.
2.7 Gyr is not run: the model has no secular evolution (mantle cooling, crustal growth, an Archean start).

## Part A: where the late crust goes (existing runs, no new simulation)

Runs: `outputs/planet-plates/long-500-seed1001-20261122/seed1001` and `outputs/review-astra/runs/LongSeed2-0ebaf05e/plates/
seed1002` (both on the old default A). Source: each run's `stats.json` series (cumulative ledgers every Myr, km^3).
Question: in which booked terms does the crystalline continent's volume change, per 50 Myr interval, and which term carries
the loss from 250 to 500 Myr elapsed? Terms: crystalline erosion, trench on continents (net), sediment accreted at
trenches, collision sediment to crust, volcanic, arcs turned continental, arcs docked, foundered roots, and the plate
ledger's parts (collision out, continental crust subducted, new nodes, holes, merges); the residual is what they leave.
Reading: the term whose change from the 0-250 Myr mean rate to the 250-500 Myr mean rate is the largest share of the
change in the net rate names the carrier (both seeds; if they disagree, both are reported and nothing is named). If the
residual carries more than half, the loss is unbooked and that is the finding.

## Part B: 1 Gyr on today's default (new run)

`Billion Year Run.cmd`: seed 1001, n 217, 1,000 Myr, threads 2, saved every 10 Myr. Known limit: after 250 Myr elapsed the
breakup schedule holds Earth's present rate (split_rule 'earth'), so the last 750 Myr have no imposed supercontinent cycle.
Read per 100 Myr: integrity (no RuntimeWarning or nan; crust ledger closure; detached area; highest node), and drift
(continental area and crystalline volume, sediment stock, plate count, land fraction, sea level on the datum, mean
continental L). The questions the comment raises:
1. Does the continent survive? The crystalline volume and area at 500 and 1,000 Myr against 250 Myr; Part A's carrier
   read on this run too.
2. Does the model make its own old lithosphere? The continental area whose thermal age is younger than the elapsed time
   (reset during the run) and older than 500 Myr by the end; mean L on self-made lithosphere against inherited.
3. Crust age: the share of continental area formed during the run (crust age < elapsed time) at 250, 500 and 1,000 Myr.
Pictures: the map at 250, 500, 750 and 1,000 Myr with `elevation_shading.CMAP`. Nothing here decides a setting; findings
name the next problem for the long-run constraint (STATE open problem 5).
