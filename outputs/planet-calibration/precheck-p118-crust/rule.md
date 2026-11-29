# Pass 118 rule (written 28 Nov before any run or reading)

## Question

Pass 117 (journal 163) named the Airy crust term: the land's lowest tenth (elevation rank 5-15% of land) stands on
31.8 km of crystalline crust against the middle's 37.4 (Earth 34.5 against 37.6), and 32% of it on crust under 30 km
(Earth 20%). Where does the low land's thin crust come from, by process?

## Method

Replays of today's default (bare PARAMS, threads 2, `state()` after every step, as the sweep runs), development seeds
1001-1006, 250 Myr. An observer books, on persistent continental plate parcels (plate id + raster node), every change
of crystalline thickness T by its cause. It changes no value; each replay's saved snapshots must equal the sweep's
(`sweep-20261128-125543/therm_read-nearest`) at 0 Myr (elevation), else the replay is void.

- A parcel's T = T_ref + (T_origin - T_ref) + the sum of its booked changes. T_ref is the start's area-mean
  continental T (a constant, so it cancels in every contrast). The origin is split by kind: the start, a new plate node
  at a gap (rift or ridge), an oceanic node turned continental (arc), a back-arc strip, and nodes the observer could not
  follow (seam and crack fills, 'unrecorded').
- Booked changes: from the world step, each component of the world's thickness increment passed through the return
  on its own (rift stretching, crust flow, subduction-zone thickening and forearc cuts, volcanism, root foundering,
  crystalline erosion, sediment turned to crust, collision volume); 'return' is the actual change at the return minus
  those components (the remap's mixing); after it, back-arc strips added to live nodes, stacking in merges and welds;
  'other' closes each parcel to its actual T every step (whatever no hook saw). Splits, merges and welds carry the
  parcels.
- Read at the nine window snapshots (-40 ... 0 Myr): world land (continental, above the run's sea) cut into the low
  (5-15%) and middle (45-55%) slices by elevation rank, as in pass 117. Each world node reads the mean of the owning
  plate's parcels whose forward-map world node it is. Per seed the window mean; the seed is the unit.

## Integrity (before reading)

Replay identical at 0 Myr; per run, 'other' and 'unrecorded' origin together at most 10% of the contrast below, else the
reading is marked partial and pass 118 ends as a fix of the observer. Coverage: the share of slice area read by a
parcel is reported.

## Decision

Let D = middle minus low of parcel T (km, six-seed mean of the window means), and D_k each term's contrast (they sum to
D exactly).

1. If one term has D_k >= 0.5 D and above 2 sem, it is named and decides pass 119's arm:
   - rift stretching: the continental rift's thinning (its stretching factors and width against Earth's rifted
     margins);
   - crystalline erosion: erosion of low continental crust;
   - crust flow: the lower crust's flow law;
   - return or other: the transfer (a numerics defect, fixed before any terrain arm);
   - an origin kind (gap, arc, back-arc strip): the thickness of that new continental crust at creation;
   - the start's origin: the start's crust distribution;
   - subduction-zone changes, collision, stacking, volcanism or foundering: that process's placement.
2. Else, if the two largest positive terms together reach >= 0.75 D and each is above 2 sem: both named, the larger
   decides.
3. Else: the thin low crust is not one process; reported, and pass 119 reads why normal 35-45 km crust stands high
   (the lithosphere and residual side of pass 117) instead.

Reported, not deciding: the slices' area shares by origin kind and origin time; the high slice; the world T against
the parcels' T (composition); the same contrast on crust under 30 km against 35-45 km crust within land.
