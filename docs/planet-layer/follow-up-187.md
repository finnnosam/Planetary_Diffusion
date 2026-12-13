# After pass 187 · Which parts of the margin have a shallow slab?

Resume with **pass 188**. No run pending. [Pass 187](journal/248_2026-12-12_pass-187.md)
found that integrating 12 Myr of trench retreat over a stationary bend predicts
long continuous strips. Most of the Andean excess lies along the wrong parts
of the margin. The Müller edges share some trench inputs and provide almost
no resolved examples of retreat through a continuing outline.

## Next comparison

Check the modern target before building another history rule. Use the published
[USGS South America Slab2 release](https://data.usgs.gov/datacatalog/data/USGS%3A5aa41473e4b0b1c392eaaf2d)
and [method](https://pubs.usgs.gov/publication/70199356) to compare slab
depth and dip across the margin. Check coverage, surface definition, signs,
uncertainty and possible shared observations first. Treat missing depth as
unknown. Follow the project download limits and pin any inputs. Set the
reading rule before looking at the correspondence.

- Check where the present-day Müller polygons include the dipping forearc,
  and whether unmapped stretches include comparably shallow inland slab.
  Compare continuous depth profiles with distance from the same cleaned
  trench before defining any categorical target. Separate distance inland
  from position along the margin. Test the arc and pass 187 predictor unchanged.
- If a usable signal remains, test whether the incoming plate distinguishes
  the shallow stretches. Consider age and independently mapped buoyant ridges
  separately. A ridge map can diagnose missing physics but generated plates
  would need to produce that information themselves. Reserve another margin
  before choosing any predictor.
- Today's geometry cannot date past removal. Require independent timing
  evidence before using any predicted retreat to reheat a column. Keep water
  fixed and the Earth Start and generated defaults unchanged during diagnosis.

Use the [pass 187 scripts](../../outputs/planet-calibration/precheck-p187-slabs/)
and local outputs/earth-slabs-187. Row zero of past.npz and reference.npz is
today. The ix array maps each column to the n = 217 grid. Use the repaired
events.npz here for arc histories, with the original dated-event arrays from
pass 186. The coverage map uses modern column positions at every age.
