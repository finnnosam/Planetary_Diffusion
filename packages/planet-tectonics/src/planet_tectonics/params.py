"""The plate layer's parameters (PARAMS: every tunable, with its source and history), the boundary-type codes and
Earth's stable-crust thickness quantiles."""


PARAMS = {
    'dt_myr': 1.,
    'ocean_thick_m': 7000.,
    # the ocean floor's basement depth by age (eighty-second pass, journal 107; isostasy.ocean_depth). 'gdh1' (as
    # built): Stein & Stein 1992, fitted to the North Pacific and the north-west Atlantic. 'earth': Earth's normal
    # floor measured on the n = 217 graph, ETOPO on dated floor (Seton et al. 2020) of normal oceanic crust (CRUST1.0
    # A1, A0) with the model's own sediment (GlobSed) and crust terms taken out, area means by age, monotone
    # (isostasy.EARTH_FLOOR_DEPTH_M): GDH1 stands 120-220 m below it beyond 10 Myr (flattening at 5.35-5.41 km
    # against GDH1's 5.65). 'earth_all': the same on every dated floor (plateaus in the mean; read only: the planet
    # has no process for thickened oceanic crust, and this spreads its volume over all floor). No fitted number.
    # Journal 106: the planet's floor stands 318 m of sea level too deep at a given age, 180 of it this.
    # Default 'earth' since the eighty-third pass (Floor Depth Sweep sweep-20261113-201653, every veto passes; journal
    # 108): the sea -494 -> -373 m on the datum, land p50 1,055 -> 987 m
    'ocean_depth_rule': 'earth',
    'cont_ref_thick_m': 38000.,    # continental crust standing at cont_ref_elev_m
    'cont_ref_elev_m': 300.,
    'rho_crust': 2830., 'rho_mantle': 3300., 'rho_water': 1030., 'rho_sediment': 2400.,
    # sediment compaction (item B-a, thirty-sixth pass). With it, `sed` is the solid (grain) thickness, of density
    # rho_grain, and the elevation reads the bulk thickness and mass of a column whose porosity falls with depth below
    # its top by Athy's law, phi0 exp(-c z) (Sclater & Christie 1980: shale phi0 0.63, c 0.51 /km on oceanic crust;
    # shaly sandstone 0.56, 0.39 /km on continental crust); pores are water-filled (below sea level, and as ground
    # water in a dry column). A 0.5 km deep-sea cover (bulk) then stands at ~1,750 kg/m^3, a 5 km basin at ~2,250-2,300. Every
    # ledger stays in solid volume (eroded crust becomes grain volume 1:1; the grains are 6% lighter than the crust).
    # Within a plate step the erosion kernels move solid heights (graph_landscape unchanged, so the 11.53 km stage is
    # untouched); the next elevation call reads bulk. False: `sed` is a layer of rho_sediment (all runs before 26 Oct).
    # Default True since the thirty-seventh pass (sweep-20261025-201623, 3 seeds: gates pass, guards hold; deep floor
    # 4,317 m vs Earth 4,205 +- 150, the control 4,524; ocean bulk sediment 569 m vs GlobSed 610)
    'sediment_compaction': True, 'rho_grain': 2650.,
    'phi0_ocean': .63, 'compaction_c_ocean_per_km': .51, 'phi0_continent': .56, 'compaction_c_continent_per_km': .39,
    # sea level from a fixed water inventory (Earth's ocean, Charette & Smith 2010): each elevation is returned relative
    # to the level that holds this volume, so a deeper or wider ocean lowers the sea instead of drowning continents.
    # Elevations are first computed on the fixed reference datum (ridges at -2,600 m, cont_ref_elev_m). None = sea
    # level fixed at the datum (before step 8)
    'water_volume_km3': 1.335e9,
    'te_m': 30e3,                  # elastic thickness for the elevation (flexural isostasy of crust and sediment)
    # continental crust thinner than cont_ref_thick_m stands at its own (local, Airy) depth instead of loading the
    # elastic plate with a negative load (eighteenth pass). Crust thinned by stretching is compensated locally (the
    # McKenzie 1978 stretching model assumes local isostasy; young rifted lithosphere is weak, Te of a few km, Watts
    # 2001). As a flexural load a narrow strip thinned to 10-20 km lifted the young ocean beside it to +2-12 km (Te 30
    # km spreads its rebound over ~70 km) and sat 2.5 km below its own depth. Thickening and the erosion of thick belts
    # stay flexural. On since 24 Oct (sweep-20261024-114002: passes the elevation tests on 3 seeds, 0% of young
    # coastal ocean above sea level vs 31-33% without)
    'thinning_local_isostasy': True,
    # thickening_local_isostasy (pass 124, journal 177): the thickened part of continental crust (positive anomaly) and
    # its densified root also stand at their local Airy level and are no load on the plate; sediment and ocean loads
    # stay flexural. Crust thickens where it deforms, and a deforming belt is weak (small effective Te while it
    # shortens), so its root forms in local balance. On Earth's own columns the flexed law spreads land heights 1,450 m
    # (IQR) against 655 observed and 985 local (pass 123, journal 175: the plate keeps narrow thickness as height).
    # False = as built (thickening flexural); built, off until its sweep
    'thickening_local_isostasy': False,
    # water_load_rule (pass 94, journal 124): how a continental column's water load is decided. 'parts' (as built): three
    # decisions per node, the crust's own Airy depth water-loaded wherever it lies below sea level, the sediment dry
    # where its bulk top stands above the crust's water-loaded level, C by the final surface; on sediment-filled thinned
    # crust the crust is water-loaded under a dry sediment load (no water in the column): -306 m on 30-35 km crust, -200
    # m on the continent's mean (precheck-p94-level/rest_split.txt). 'column': one decision, the column's air-loaded
    # local level (crust, densified root, sediment's bulk height less its dry mass) against sea level: wet columns
    # water-load crust and sediment, dry ones neither (1-D Airy, the law elevation_check's gate already reads). No value.
    # 'column' adopted 20 Nov (pass 95, journal 126: Water Load Sweep sweep-20261119-215825, every veto passes)
    # 'displaced' (pass 164): the change in water depth from loading the basement, first estimated at local
    # Airy balance, then corrected for plate bending. Includes submerged fills whose top emerges.
    # Default since the Displaced Water Sweep (11 Dec, journal 225).
    'water_load_rule': 'displaced',
    # ocean floor eroded below its sediment loses the rest from its crust (eighteenth pass): before, the clamp
    # dsed >= -sed dropped it from the ledger while the material was deposited elsewhere (8 km^3/yr created from
    # nothing with Earth rifting). False = the old leak, for reproducing earlier runs only
    'ocean_crust_erosion': True,
    # sediment on continental crust as its own layer (twentieth pass): deposits on continental nodes go to `sed`
    # (rho_sediment, a flexural load like ocean-floor sediment: dry where its top stands above sea level, displacing
    # water below), and erosion takes that sediment first, then the crust. Before, deposits became crust of rho_crust:
    # filling 1 m of water on a submerged margin took (rm-rw)/(rm-rc) = 4.8 m of material instead of
    # (rm-rw)/(rm-rs) = 2.5 m, so margins trapped ~2x Earth's volume and old rifted margins thickened into abrupt
    # edges (nineteenth pass, margin_age_probe). Sediment on continental crust consumed in a collision joins the
    # receiving belt's crust (sediments are folded and metamorphosed into orogens). CRUST1.0's total thickness counts
    # crust + sediment, so the reviews (crust_review, margin_width) compare that sum. False = deposits booked as crust
    # (all runs before 24 Oct). On since 24 Oct (sweep-20261024-143735: passes the elevation tests on 3 seeds)
    'continental_sediment': True,
    'threads': None,              # threads for the spherical-harmonic flexure (None: all cores)
    # coarse erosion: the landscape model's surface processes at the plate grid (calibrated: scripts/calibrate_coarse_erosion)
    'erosion': True, 'erosion_substeps': 4,
    # K factor, incision threshold theta (A^m S at 46 km) and slope cap Sc from Earth: the law fitted to OCTOPUS 10Be
    # basin-averaged erosion rates on ETOPO at this grid (fifteenth pass, scripts/erosion_law_check.py). Every sweep
    # passed these explicitly from 23 Oct; defaults since 29 Oct. Before: K 0.75 (sweep-20261018-164500), theta 8
    # (step 6) then 6 (sweep-20261022-194148), Sc 0.05; reviews read old runs with crust_review.LEGACY_DEFAULTS
    'erosion_K_factor': 1.0, 'erosion_Sc': .036, 'erosion_Kd_factor': 4.,
    'erosion_theta': 200.,
    # which surface the incision threshold erosion_theta holds (eighty-fifth pass, journal 110; 'cover' adopted in the
    # eighty-sixth, journal 111, Sediment Cover Sweep sweep-20261115-141434). 'bedrock' (the default until then): every
    # surface; a node below the threshold only receives sediment, so loose deposits on low-gradient land
    # (plains, plateaus) never leave by rivers (the planet keeps ~90% of what it erodes on its continents, its high
    # land 2-3x Earth's sediment, export 2 against Earth's 4-8 km^3/yr). 'cover': the threshold is bedrock's (the
    # stream power a river needs to cut rock, as OCTOPUS's 10Be rates measure it); the continental and oceanic
    # sediment layer is loose and entrained by the same law without it (Yuan et al. 2019 at theta = 0) down to its
    # base. No new number
    'sediment_entrainment': 'cover',
    # sediment_rock (pass 95, journal 126): which part of the sediment layer is loose. 'none' (as built): all of it, so
    # under 'cover' the whole layer is entrained without bedrock's threshold, also Earth's old platform cover (the
    # start's stable cover leaves the high land within ~40 Myr and settles low: journal 116; the planet's cover is
    # 0.35x Earth's on 40-45 km crust, 1.7x on 20-25: precheck-p94-level/level_split). 'burial': each plate carries a
    # rock layer (solid m, <= its sediment): sediment buried deeper than rock_depth_m (bulk, below the column's top)
    # turns to rock (lithification), and the start's continental cover is rock (Earth's stable cover is Palaeozoic-
    # Mesozoic sedimentary rock); only the loose top is the cover the 'cover' law entrains at theta 0, rock erodes by
    # the bedrock law (theta, K as crystalline: no new erosion number). Needs sediment_entrainment 'cover'. Default
    # 'burial' since the Rock Cover Sweep (sweep-20261120-190819, ninety-sixth pass, journal 129: every veto passes;
    # the continents on the datum p25 / p50 / p75 -143 / 192 / 603 -> -17 / 349 / 796 m against Earth's 109 / 328 /
    # 744; land 22.8 -> 26.0%; level_split's sediment gap -194 -> -75 m; export 9.0 -> 6.8 km^3/yr)
    'sediment_rock': 'burial',
    # rock_depth_m: bulk burial depth at which sediment is rock: the onset of quartz cementation, 70-80 C (Walderhaug
    # 1994; Bjorlykke 1999: mechanical compaction to 2-3 km, chemical below), at Earth's mean sedimentary-basin gradient
    # ~30 C/km from a 10 C surface: 2.0 km (measured onset, assumed gradient; mudrocks are compacted to rock by then)
    'rock_depth_m': 2000.,
    # kernel_units (pass 132, journal 186): how the erosion kernels' change is booked into the column. 'surface' (as
    # built): the kernels are closed in surface (bulk) volume and a node's surface change is booked as solid sediment,
    # so with sediment_compaction the column moves by that solid's bulk height (up to 1 / (1 - phi0) = 2.3x on thin
    # continental cover) and the kernel's loose cover is a solid thickness used as a height (pass 131: this carries
    # +1.61 of the low basins' digging). 'column': every surface process carries solid volume, its laws act on the
    # bulk surface, and each node's surface is reset to its column (the model's own compaction law) after every
    # process: the surface before isostasy is the one the kernels set and the solid ledger closes. No new number.
    # Default 'column' since pass 132 (Kernel Units Sweep: every veto passes; holes, islands, crossings, shore step and
    # sub-sea basins fall on both seed sets). 'surface' replays runs made before 2 Dec.
    'kernel_units': 'column',
    # Pass 192. Fill lakes to the solid capacity of the compacting column.
    # 'linear' replays the original estimate at the starting porosity.
    # Pass 195. 'coupled' also deducts that capacity in the incision iterations.
    # 'exact' traps the same sediment only in the final budget traversal.
    'lake_fill_rule': 'exact',
    'stable_erodibility': .15,    # old crust relative to fresh orogens (as the test bed)
    'orogen_erodibility_tau_myr': 50.,
    # which crust resets the orogeny clock (erodibility 1, decaying with orogen_erodibility_tau_myr) (twenty-fourth
    # pass). The 46 km erosion law was calibrated with erodibility 1 inside Bird's (2003) orogens (16% of Earth's land,
    # 76% of its land above 2 km; scripts/erosion_law_check). 'collision' (until now): only nodes receiving collision
    # volume, which left shortening belts and collapsed crust at the stable erodibility (young-orogen erodibility on
    # 1-2% of the planet's land, twenty-third pass). 'belt': also the subduction belt on overriding continental crust
    # (within 2 sigma of subduction_d0_cont_km, where 95% of the belt's added volume goes, while the trench
    # converges) and crust in the collapse regime (thicker than collapse_thick_m: hot, weak crust). 'strain': also
    # every continental node whose crust thickens or thins tectonically faster than orogen_strain_rate
    # (|tectonic thickening| / thickness: the areal dilatation of incompressible crust). 3.5e-9 /yr is measured:
    # the threshold at which GSRM v2.1's areal dilatation (Kreemer et al. 2014) flags as much of Earth's land as
    # Bird's orogens cover (17%; it flags 59% of orogen land, 8% of the rest, 67% of land above 2 km;
    # scripts/earth_deformation). Default 'belt' since the interior sweep (sweep-20261024-193840, twenty-fifth pass;
    # 'collision' before)
    'orogen_rule': 'belt', 'orogen_strain_rate': 3.5e-9,
    # subduction zones (overriding plate): thickening flux per unit trench length = convergence rate x H, spread as a
    # Gaussian band at distance d0 from the trench; oceanic overriding plates: island arcs, which become continental
    # crust once thick enough.
    # Continental margins, two modes:
    #  * margin_shortening False (the 18 Oct Andes-type belts, sweep-20261018-144253): H_cont 2,500 m of *new* crust per
    #    m of convergence. It stood in for Andean shortening + arc magmatism but added 5-8 km^3/yr of volume (Earth's
    #    arc addition at continental margins ~1.0; Scholl & von Huene 2009), which the trenches recycled (step 8,
    #    follow-up 1, tenth pass).
    #  * margin_shortening True (23 Oct): upper-plate shortening moves existing crust into the belt, volume conserved
    #    per trench segment: rate s = max(0, upper plate's trenchward speed - rollback_mm_yr) (Oncken et al. 2006:
    #    Central Andes shortening ~ upper-plate westward drift - slab rollback, which held at ~17 mm/yr; present
    #    shortening 9-12 mm/yr). The volume s x T (T: local crust thickness) per unit trench length comes from a
    #    foreland band at foreland_d0 +- foreland_sigma behind the belt (underthrust foreland; lateral crust flow
    #    refills it from the interior; the plate raster cannot lose area inside a rigid plate) and is added to the
    #    belt at d0 +- sigma. New volume is only arc magmatism, arc_H_cont_m x convergence (750 m: ~40 km^3 per km of
    #    trench per Myr at 54 mm/yr, Earth's ~1.0 km^3/yr over ~25,000 km of continental-margin trench)
    'subduction_H_cont_m': 2500., 'subduction_d0_cont_km': 150., 'subduction_sigma_cont_km': 60.,
    # Every sweep passed True from 23 Oct (Earth's margin budget, thirteenth and sixteenth passes); default since 29 Oct
    # (before: False, with subduction_H_cont_m as new crust)
    # rollback_mm_yr 9 since 19 Nov (pass 93, journal 122; Back Arc Sweep sweep-20261119-182758, adopted with
    # backarc_extension): Earth's mean trench rollback in the SB04 frame, 0.9 +- 3.0 cm/yr over 166 transects (Lallemand
    # et al. 2008 Table 2); its regime split on the planet's continental overriding trench lay nearest Earth's. Before:
    # 17 (Oncken et al. 2006's Central Andes)
    'margin_shortening': True, 'rollback_mm_yr': 9., 'arc_H_cont_m': 750.,
    'foreland_d0_km': 350., 'foreland_sigma_km': 100.,
    # backarc_extension (ninety-second pass, journal 119): the extensional branch of the same kinematic identity
    # (Heuret & Lallemand 2005: upper-plate deformation = its trenchward speed - the trench's rollback; Lallemand et al.
    # 2008: compression where positive, extension where negative), which the shortening rate's max(0, .) discards.
    # Where an overriding trench node on continental crust has u - rollback_mm_yr < 0, the upper plate extends at
    # e = rollback - u: the arc-forearc block moves trenchward at e, so the overriding plate claims the oceanic node in
    # front of the trench (probability e x dt x trench length per node / that node's area each step, drawn from the
    # run's own stream [seed, 10]) and the same area opens behind the arc as pure shear of that segment's back-arc band:
    # the band gives the new node its crust, a_f x the band's weighted mean thickness, each band node thinning as
    # T exp(-c) (the rift's pure-shear form; volume conserved, ledger 'backarc'), never below breakup_thick_m (back-arc
    # spreading would take over), its lithosphere stretched with it (lithosphere.stretched_age). Band weight by
    # distance from the trench: Earth's excess thin crust (CRUST1.0 total 20-30 km over its share beyond 1,500 km of
    # subduction) by distance to Bird 2003's subduction steps, 200-1,500 km in 100 km bins (BACKARC_PROFILE_*; pass 92,
    # precheck-p92-backarc/thin_by_trench.py: excess-weighted mean 745 km, sd 340). No fitted number. Default since
    # 19 Nov (pass 93, journal 122: Back Arc Sweep, every veto passed; with rollback_mm_yr 9 the regime split nearest
    # Earth's); before: False
    'backarc_extension': True,
    # backarc_strip (pass 198): 'any' accepts every positive supply.
    # 'breakup' needs enough volume for a new continental cell at its
    # raster area. 'reserve' also protects the same floor on each donor
    # after competing withdrawals. Neither rule moves a partial front.
    'backarc_strip': 'reserve',
    # rollback_rule (ninety-second pass, journal 119): the trench's rollback in u - rollback, for both branches.
    # 'fixed': rollback_mm_yr everywhere (Oncken et al. 2006's Central Andes, 17 mm/yr). 'lallemand': Lallemand et
    # al. 2008's neutral-arc relation in the SB04 hotspot frame (Steinberger et al. 2004; the frame tied to the deep
    # mantle, as the model's world frame is the frame of its drag against the mantle), Vup = 0.24 Vsub - 1.4 cm/yr over
    # their 166 transects: the trench rolls back at rollback_sb04_mm_yr - rollback_sb04_slope x Vsub, Vsub the
    # subducting plate's speed toward the upper plate (mean over the node's oceanic neighbours on other plates). On
    # the planet's continental overriding trench (start_sediment-all, -40 ... 0 Myr; precheck-p92-backarc/
    # trench_kinematics.txt): beyond +-5 mm/yr shortening / extending 0.15 / 0.62 under 'fixed' 17, 0.50 / 0.24 under
    # 'lallemand'; Earth's continental upper plates 0.21 / 0.11 (Lallemand 2008 Table 1). No fitted number
    'rollback_rule': 'fixed', 'rollback_sb04_mm_yr': 14., 'rollback_sb04_slope': .24,
    # shortening_match (sixty-fifth pass, journal 87): the belt was renormalised to the continental nodes a segment has,
    # so a segment whose belt is missing (an oceanic forearc, or a few continental nodes in the Gaussian's tail) put its
    # whole foreland's volume on them: +20-120 km of crust in one Myr at one node in a third of all steps (Earth's
    # Andes ~2 km/Myr), held up by the plate (Te 30 km) as towers (pass 65 probes). True: every belt node receives the
    # trench flux at its own Gaussian weight (s x the foreland's thickness x g_belt), as the foreland gives s x T x
    # g_fore, and the segment moves the smaller of the two volumes. No new number
    # Adopted 6 Nov (Breakup History Sweep sweep-20261105-211423, combo-05; journal 88)
    'shortening_match': True,
    # arc_H_ocean_m: island-arc addition per m^2 of ocean consumed (under trench_flux 'consumed'): Earth's 30-95
    # km^3/Myr per km of intra-oceanic arc (Dimalanta et al. 2002) over Bird 2003's intra-oceanic closing rate gives
    # ~1,000 m (journal 57). 300 m was the old band-law value (it stood beside the band law's 1.7-2.7x over-count of
    # ocean-arc trench; no measurement). Adopted 16 Nov (Arc Accretion Sweep sweep-20261115-213654, arm D; journal 114)
    'arc_H_ocean_m': 1000., 'arc_d0_km': 150., 'arc_sigma_km': 50.,
    'arc_to_continent_thick_m': 20000.,
    # 'carry' keeps the constructed arc as a flexural load within the converted
    # column until erosion or thinning removes it. 'reset' is the old switch.
    'arc_load_rule': 'reset',
    # B-d (thirty-ninth pass): arc crust docks instead of subducting. With arc_accretion, oceanic crust thicker than
    # ocean_thick_m that a trench consumes hands its excess to the overriding plate's node as volume (as collision
    # volume): all of it where the column is at least arc_buoyant_thick_m (Cloos 1993: island arcs thicker than ~15 km
    # are buoyant enough to collide), else its upper arc_accrete_upper_m (Tetreault & Buiter 2014, Solid Earth 5: "only
    # the upper 2-5 km of arc crust are accreted onto continents through thin-skinned thrusting"); the normal 7 km of
    # basement subducts. Received on continental crust it is an arc-continent collision (orogeny marked).
    # Adopted 16 Nov (Arc Accretion Sweep sweep-20261115-213654, arm D; journal 114).
    'arc_accretion': True, 'arc_buoyant_thick_m': 15000., 'arc_accrete_upper_m': 3500.,
    # where docked arc crust on an oceanic overriding plate is spread (pass 138, journal 195). 'trench' (as built): over
    # the band of its nearest overriding trench node, normalized over whatever band nodes that node has; on a staircase
    # boundary a node's band can hold only nodes far from arc_d0_km, and the whole volume landed on one node (168 km in
    # one step: the 9,540 m tower of pass 137). 'owner': routed to the nearest trench node of the plate that owns a
    # band, as trench_flux 'consumed' routes the arc flux (crust_kernels.spread_to_band_owner); conserved; not adopted:
    # it funnels several trench nodes' volume onto a two-node band (+78 km in one step). 'area' (pass 139, journal
    # 196): crust docks with its own area; a trench node whose band (Gaussian-weighted) is smaller than the area docked
    # onto it takes in the other trench nodes it meets walking over its plate (then across plates, for a one-node
    # speck) until it is not (crust_kernels.spread_to_band_area). No number. Adopted 4 Dec as a defect fix (Dock Area
    # Sweep sweep-20261204-190046 / -202654, arm B; journal 196): largest one-node docking gain 77 / 116 km -> 12 / 11.
    'dock_spread': 'area',
    # B-d2 (fortieth pass): what feeds the trench fluxes (continental and island arcs, subduction erosion). 'band': each
    # overriding trench node adds closing rate x H x a Gaussian in trench distance, so the flux follows the node-typed
    # trench, which on the planet's rough boundaries runs 1.2-2.7x the true line (ocean arcs 1.7-2.7x the contour's
    # intra-oceanic consumption; on three of six seeds more arc crust than the whole planet's subduction consumed).
    # 'consumed': the oceanic area a trench consumed last step (m^2, at the world node it disappeared under) goes to the
    # nearest overriding trench node of that plate; each term adds area x H, spread over that node's band with its
    # Gaussian, normalized over the band (so a straight trench gets the 'band' law with v = consumed area / length).
    # Earth's H values are per m of convergence per m of trench, i.e. per m^2 consumed. Adopted 16 Nov (Arc Accretion Sweep sweep-20261115-213654, arm D; journal 114).
    'trench_flux': 'consumed',
    # B-d2 (fortieth pass): which side of an ocean-ocean subduction boundary is the trench (downgoing) side. 'node': each
    # node by its own crust age against its neighbour's (as built); the overlap resolution meanwhile consumes crust by one
    # polarity per plate pair (_ocean_polarity), and the two disagree at ~22% of oceanic overriding-typed nodes (seed 1001,
    # -245..-178 Myr): arcs grow on the downgoing plate and slab pull goes to the overriding one there. 'pair': where the
    # pair overlapped this step, the node follows that polarity; elsewhere the node rule. Adopted 16 Nov (Arc Accretion Sweep sweep-20261115-213654, arm D; journal 114).
    'trench_polarity': 'pair',
    # B-d3 (forty-second pass): when a convergent boundary becomes a subduction zone with a slab. 'instant' (as built):
    # every convergence above boundary_min_mm_yr with ocean on one side is a trench with slab pull and an arc from its
    # first step, so the planet has no slow oceanic convergence without a slab (Bird 2003's OCB: 17.4k km, closing p50
    # 7 mm/yr; 94% of the planet's convergent boundary subducts, Earth's 56%). 'convergence': a slab sustains itself only
    # after slab_init_km of underthrusting at that place (M: Gurnis, Hall & Lavier 2004, G-cubed 5, Q07001: the older
    # plate must be underthrust ~100-150 km before forced convergence becomes self-sustaining subduction, and the
    # cumulative convergence, not its rate, sets the force balance; Hall et al. 2003, EPSL 212: ~100 km); midpoint 125.
    # Until then the boundary is CONVERGENT (no slab): no slab pull, no arc, no subduction erosion, no margin shortening,
    # no extra resistance (Hall et al. 2003: the resisting forces are small against the driving ones); crust is still
    # consumed by the overlap rule. The convergence is counted on the overriding plate's raster ('slab', km) beside its
    # edge; an opening (ridge-typed) edge detaches the slab; the subduction-initiation event (old ocean founders on its
    # own: spontaneous initiation, Stern 2004, EPSL 226) starts with its slab. Default 'instant' until a sweep decides.
    'subduction_initiation': 'instant', 'slab_init_km': 125.,
    # subduction erosion: the trench removes crust from the base of the overriding plate near it (forearc), the
    # main continental loss balancing arc growth on Earth (~1.3-1.7 km^3/yr); flux = convergence x H_se. On oceanic
    # crust only arc crust above ocean_thick_m can be removed
    'subduction_erosion_H_m': 700., 'subduction_erosion_d0_km': 50., 'subduction_erosion_sigma_km': 40.,
    # share of trench sediment scraped onto the overriding plate. Earth (von Huene & Scholl 1991): ~20% at small and
    # medium prisms (16,300 km of trench), ~30% at large prisms (8,200 km), none at nonaccretionary margins
    # (19,000 km): 0.13 length-weighted. 0.75 (18 Oct) matched Earth's *absolute* sediment subduction (~1.65
    # km^3/yr) while the deep-sea sink deleted half the export; with the sink closed it returned three quarters of
    # all exported sediment to the continents (a loop of gain up to 4; tenth pass). Every sweep passed 0.13 from 23 Oct;
    # default since 29 Oct (before: 0.75)
    'sediment_accretion': .13,
    # continental rifting: a gap opening between continental crust is stretched continental crust (rift_thinning x its
    # neighbours' thickness, volume taken from them) until it would be thinner than breakup_thick_m; then ocean floor
    # breakup 17.5 km since 22 Oct (sweep-20261022-194148; 20 km left rifted margins one cell wide and only ~15% of the
    # continental crust under water, Earth ~29%)
    # 10 km since 24 Oct (twenty-first pass, with rift_rule pure_shear; Earth's hyper-extended margins break up at
    # ~5-15 km); 17.5 km was fitted with the node rule (sweep-20261022-194148)
    'rift_thinning': .6, 'breakup_thick_m': 10000.,
    # the volume for a rift gap comes from continental crust within rift_width_km of it (linear taper), not only
    # from its direct neighbours, so rifted margins thin over a necking zone (Earth: ~50-200 km) instead of one cell.
    # 100 km since 24 Oct (the realistic-margin value used in every sweep since 23 Oct; 0 before)
    'rift_width_km': 100.,
    # how a rift gap's crust is set (twenty-first pass). 'node': rift_thinning x its continental neighbours' mean
    # thickness, a factor per grid cell (38 -> 22.8 -> 13.7 km -> breakup: ~2 cells of stretched crust per side at any
    # resolution, 45-70 km of thin crust per km of passive edge against Earth's 140). 'pure_shear': the gap is the new
    # area of a stretching zone of half-width rift_width_km (linear taper of the strain rate from the gap cell's edge,
    # through continental crust only); every zone node thins as pure shear, T exp(-c) with c its share of the opened
    # area, and the gap receives exactly the volume the zone loses, i.e. the strain-weighted mean thickness of the
    # zone. The gap breaks up (ocean floor) when that mean is below breakup_thick_m. Stated in km, so a margin's profile
    # does not depend on the cell size; a stretched zone keeps thinning while the rift stays open, which gives the
    # hyper-extended domain (crust ~10 km over 70-200 km, Brune et al. 2014) and a necking zone at its inner edge.
    # pure_shear since 24 Oct (sweep-20261024-173200, 3 seeds: passes the elevation tests; thin crust per km of passive
    # edge 130-144 km at 1 degree vs 58-83 with 'node', Earth 140). 'node' reproduces earlier runs
    'rift_rule': 'pure_shear',
    # the new area a pure-shear rift gap opens (pass 110, journal 148; rift_rule 'pure_shear' only). 'world': the gap's
    # world cell (as built). The zone then gives the world cell's volume while the plate rasters switch on the nodes
    # whose forward nearest node is the gap, whose area differs (the nearest-node maps are not one to one): the crust
    # budget's update part carries the difference, which 'nearest''s writeback hid (journal 147). 'plates': the area the
    # owning plate's raster switches on over the gap this step, so the zone gives exactly the volume the new plate
    # nodes take; a gap no plate node opens over takes no volume and is shown as the zone's crust, carried by no plate.
    # No number added. Default 'plates' since pass 112 (journal 153; Transfer Sweep sweep-20261127-192554 / -195437,
    # with remap_rule 'overlap': every veto on 1001-1006 and 2001-2006; adopted as a numerics fix)
    'rift_area': 'plates',
    # pelagic (biogenic and wind-blown) sediment on the ocean floor, m/Myr of grain thickness (sed, with
    # sediment_compaction) on every oceanic node. Earth (seventy-fourth pass, journal 97; precheck-p74-pelagic/
    # earth_pelagic.py): GlobSed v3 (Straume et al. 2019) on Seton et al. 2020 floor ages, n = 217, far from land and
    # trenches, as grain by the ocean's Athy column: sum(a S) / sum(a age) = 1.41 / 1.12 / 1.01 m/Myr at >= 800 / 1,200 /
    # 1,600 km from the continent (trench >= 500 / 500 / 800 km); the planet holds 11 m there at 54 Myr (Earth 150 m bulk),
    # so the 1,200 km class is pelagic: 1.1 (2.7 m/Myr bulk). Uniform: the carbonate compensation depth's control is left
    # out (assumed). Default 1.1 since the Pelagic Sweep (sweep-20261108-150308, seventy-fifth pass, journal 99: every
    # veto passes; sea +91 m on the datum, land p50 -134 m, far ocean 126 m bulk against Earth's 150); 0 before
    'pelagic_m_myr': 1.1,
    # continental shelves (planet_tectonics.shelf): wave transport in shallow water, kappa_wave * exp(-depth / wave_base),
    # and coastal retreat at cliff_retreat_m_yr damped by the water in front of the coast; run after every coarse
    # erosion substep. shelf_kappa_m2_yr = 0 turns it off. On since 22 Oct (sweep-20261022-194148: 3e4 / 0.003 with
    # breakup 17.5 km; on one-cell margins it had no effect, sweep-20261021-182714)
    'shelf_kappa_m2_yr': 3e4, 'shelf_wave_base_m': 50., 'cliff_retreat_m_yr': .003,
    # marine diffusion of the landscape kernel (graph_landscape.surface_step: Kd_marine, 2e3 m^2/yr, on every sea node
    # shallower than 1,000 m, at every depth alike; tuned in the 11.5 km test bed). 'uniform' (as built): the plate
    # layer runs it as the kernel does. 'none': off on the plate grid; marine transport is the shelf law (wave
    # transport decaying with depth, Kaufman et al. 1991) and the gravity paths (deltas and graded shelves, the margin
    # wedge, fill_and_spill's turbidites). On the 46 km grid the uniform term moves ~400 m/Myr across a 450 m step
    # between neighbours, below wave base as above it, and cuts the drowned continent's crust where its cover is gone:
    # the planet's submerged continent deepens with distance from land as a diffusive ramp (p50 -150 / -249 / -356 /
    # -467 / -585 m at 0-50 / -100 / -150 / -200 / -300 km) where Earth's is a shelf (-51 / -147 / -212 / -236 / -293;
    # precheck-p97-tail/shelf_profile.py). No new number (ninety-seventh pass, journal 130). 'none' since 21 Nov
    # (ninety-eighth pass, journal 131; Marine Diffusion Sweep, sweep-20261121-095209: passes every veto; continents on
    # the datum p50 417 -> 379 m, land 26.6 -> 27.2%, the drowned band 6.6 -> 5.8% of the surface)
    'marine_diffusion': 'none',
    # deep-sea sediment: the landscape kernels' marine step places sediment only on shelves (within 150 km of land) and
    # drops the rest ("to the deep sea", right for a regional window). On the planet that deleted ~7 km^3/yr, more
    # than the continents' net loss (step 8 follow-up 1). Kept, the rest ponds where its path ended and fills the
    # sea-floor lows from the bottom up (graph_landscape.fill_and_spill: turbidites, abyssal plains), then rides the
    # ocean floor to the trenches like any other sediment. (A first version spread it by diffusion over the connected
    # open sea; enclosed pockets could not pass it on and grew 20-250 km towers.) False = the old sink
    'keep_deep_sediment': True,
    # S, the margin wedge (sixty-first pass, journal 83): what overflows the graded shelf
    # is deposited in front of its source, up to Earth's measured profile seaward of passive continental edges, on its
    # way down (the marine path and fill_and_spill's turbidite paths), before any rest fills the sea-floor lows (turbidites and contourites build the slope and rise beside their source).
    # Without it the planet has no continental rise (floor 0.25-0.85 km deeper than Earth's within 200 km of passive
    # edges) and spreads its detritus to far basins and trenches (journal 82). The profile is measured on this grid
    # (n = 217): ETOPO p50 depth (m, ice out) by distance (km, bin centres) from the label-free continent (CRUST1.0
    # crust + sediment >= 20 km), ocean nodes > 300 km from any Bird PB2002 boundary (pass 60, margin_bathymetry);
    # applied where it was measured (column < margin_wedge_edge_m, > margin_wedge_boundary_km from the planet's
    # boundaries), to margin_wedge_max_km. No fitted number. Default True since the Margin Rise Sweep
    # (sweep-20261114-104046, eighty-fourth pass, journal 109: every veto passes; booked 0.01 km^3/yr, the sea +3 m:
    # inert while the deep-sea supply is small)
    'margin_wedge': True,
    'margin_wedge_profile': ((25., -2083.), (75., -2827.), (125., -3302.), (175., -3582.), (250., -3948.),
                             (400., -4412.), (600., -4633.), (850., -4761.)),
    'margin_wedge_max_km': 1000., 'margin_wedge_boundary_km': 300., 'margin_wedge_edge_m': 20e3,
    'mantle': True,                # dynamic topography and hotspots (planet_tectonics.mantle)
    # dynamic topography (planet_tectonics.mantle): std 800 m to spherical-harmonic degree 30 with a flat (slope 1) spectrum,
    # chosen by the step 8 sweep (sweep-20261017-223508: texture 0.23 vs 0.77 for the old 400 m / degree 12 / slope 2.5;
    # residual topography on Earth is +-~1 km with power to degree ~30, Hoggard et al. 2016, the high end of estimates)
    # (sweep-20261018-144253, scored with arrangement and budget too, then preferred 500 m)
    'dyn_std_m': 500., 'dyn_lmax': 30, 'dyn_slope': 1., 'dt_knot_myr': 40.,
    # D (journal 66; built in the forty-sixth pass): the dynamic topography's source. 'random' (as above: plate-blind
    # knot fields, fitted). 'slabs': the instantaneous free-slip mantle flow driven by the planet's own slab record
    # (planet_tectonics.mantle_flow): radial viscosity from data/mantle/visc.sh08 (Earth profile 'sh08'), parcels with
    # the lithosphere's thermal mass excess (the planet's GDH1 subsidence) along the mean deep slab dip (Lallemand et al.
    # 2005: 58 +- 14 deg below 125 km) at the closing rate to 660 km, then sinking at 12 mm/yr (van der Meer et al.
    # 2010, 2018: 10-15 mm/yr in the lower mantle) to 2,850 km; only density below flow_z_cut_km drives the flow
    # (below cratonic keels; Steinberger et al. 2019 cut at 220-350 km); degrees 1..flow_lmax (the Earth models'
    # truncation). Applied x rho_m / (rho_m - rho_w) where the node was under the sea last step (GDH1's water
    # loading). Hotspot swells and volcanism are unchanged. No fitted number.
    # 'measured' (fifty-eighth pass, journal 80): plate-blind knot fields like 'random', but with Earth's measured
    # residual-topography spectrum per degree to l 30 as published (mantle.VD2020_POWER_KM2: Valentine & Davies 2020,
    # expected posterior power of their model of the high-accuracy oceanic data; rms 0.58 km water-loaded, 0.29 of it
    # at l 1-3), held air-loaded and water-loaded under the sea as 'slabs' is, blended between knots at constant
    # variance (no pulse). dyn_std_m, dyn_lmax and dyn_slope do not apply. No fitted number. Default 'measured' since
    # 6 Nov (combo-05 of sweep-20261105-211423, journal 88; it replaces the fitted 'random' field) to 21 Nov.
    # Default 'slabs' with flow_power 'measured' since 21 Nov (the hundredth pass, journal 134: arm
    # dyn_rule-slabs_flow_power-measured of sweep-20261121-133838 passed every veto; the measured field's power per
    # degree, placed by the planet's own slab record instead of random phases)
    'dyn_rule': 'slabs',
    # Mantle water loading (journal 228). 'lagged' uses the last erosion mask.
    # 'continuous' applies the air field at the current surface, including hotspot swells.
    'mantle_water_rule': 'lagged',
    'slab_dip_deg': 58., 'lm_sink_mm_yr': 12., 'flow_z_cut_km': 300., 'flow_lmax': 31,
    'viscosity_file': None,        # None: data/mantle/visc.sh08
    # the slab's density anomaly with depth: 'constant' keeps the surface expansivity of GDH1 (3.1e-5 /K) at all
    # depths; 'depth' scales each load layer by alpha(z) / 3.1e-5 from mineral physics (mantle_flow.alpha_ratio:
    # Steinberger & Calderwood 2006, 2.08e-5 at 660 km, 2.5e-5 below 670 km, 1.0e-5 at the CMB): the mass and the
    # temperature deficit of a parcel are kept, its density anomaly falls with alpha. Added by the forty-sixth pass's
    # rule (P-d high in the cloud pre-check with 'constant': 1,010 m rms against the proxy's 222; 'depth' 623 m).
    # Earth's tomographic densities carry the decrease already, so 'depth' is the like-for-like counterpart.
    # 'thermo' (fifty-first pass, journal 72; the default for 'slabs' since): the slab's own thermodynamics from
    # SLB2011 (mantle_flow.thermo_ratio): its entropy deficit is kept, so its temperature deficit grows along the
    # adiabat; 1.09x 'depth' at 825 km, 1.6x at 2,825 km; Earth's record (E3) 645 m against 'depth' 516 m
    'slab_alpha': 'thermo',
    # the slab flow's amplitude (dyn_rule 'slabs' only; ninety-ninth pass, journal 132): 'flow' keeps the flow's own
    # (as built: 727 m rms air-loaded on six seeds, 3.3x Earth's whole observed signal, journal 68; the instantaneous-
    # flow gap, Hoggard et al. 2016, parked). 'measured': the flow's pattern, each degree rescaled to Earth's measured
    # residual-topography power (Valentine & Davies 2020, as dyn_rule 'measured' reads it, l 1-30, air-loaded): the
    # measured field placed by the planet's own slab history. No number fitted. Default 'measured' since 21 Nov
    # (the hundredth pass, journal 134; with dyn_rule 'slabs')
    'flow_power': 'measured',
    # which share of each degree's measured power the slab record places (with flow_power 'measured'; pass 101,
    # journal 136): 'all': the whole of it. 'earth_corr': max(r_l, 0)^2, r_l the measured degree correlation of Earth's
    # residual topography (Valentine & Davies 2020) with the same flow on Earth's own subduction history (E3, Muller et
    # al. 2019; mantle.EARTH_SLAB_CORR: l 1-2 r 1.00 / 0.88, l 3 0.32, l 4-30 ~0); the rest of the power is a plate-
    # blind field like dyn_rule 'measured''s. The total power stays Earth's. No number fitted. Default 'earth_corr'
    # since 21 Nov (pass 102, journal 137; moot unless dyn_rule 'slabs' with flow_power 'measured')
    'flow_placed': 'earth_corr',
    # Time interpolation of the plate-blind residual only. 'ease' stops at each map.
    # 'arc' follows a unit-variance cubic at constant expected RMS speed (pass 206).
    'residual_time': 'arc',
    # basal traction (with force_law 'torque' and dyn_rule 'slabs'): basal drag acts on the plate's velocity relative
    # to the free-slip flow, C_b (1 + (keel - 1) c)(v_flow - v_plate), so it uses the existing drag coefficients and
    # adds none (journal 66, section 2). Swept only after its paired probe passes (P-h)
    'basal_traction': False,
    # plate splitting (Poisson events). Rifting: rate per Myr for a 100 Mkm^2 plate, scaled by area and doubled for
    # mostly continental plates; halves diverge at split_speed_cm_yr. suture_weakness: see rift_line (as built, 'voronoi',
    # the line's cost is lowered on belts, which moves the two fronts' meeting line off them, not onto them: journal 94)
    'split_rate_per_myr': .006, 'split_min_area_mkm2': 12., 'split_speed_cm_yr': 2., 'suture_weakness': .6,
    # the opening of a split that crosses a continent (seventieth pass, journal 93): 0 (as built) opens it at
    # split_speed_cm_yr (2, assumed) like an ocean-only split. Earth's rifts open slowly (< 10 mm/yr full rate) and then
    # accelerate abruptly to a fast phase, more than 35 mm/yr within 6 Myr in the South Atlantic, breaking up ~10 Myr
    # later (Brune et al. 2016, Nature 536, 201; a rift-intrinsic strength-velocity feedback); split_rule 'earth' times
    # its splits by Earth's floor production beside continent (floor <= 10 Myr old), i.e. the fast phase, so a value
    # here is that phase's full rate. The halves then relax to the force law (tau_speed_myr, tau_axis_myr). Ocean-only
    # splits keep split_speed_cm_yr. Default 3.5 since 7 Nov (Rift Speed Sweep, sweep-20261107-191259, journal 94)
    'rift_speed_cm_yr': 3.5,
    # where a split's line runs (seventy-first pass, journal 94). 'voronoi' (as built): the boundary between the
    # cost-distance regions of two random seeds far apart in the plate, each edge's cost its length x a random wiggle x
    # (1 - (w_a + w_b)/2) with w = suture_weakness on belts (orog set): cheap belts let a front through fast, so the
    # line falls off them. 'weak': continents deform and break where their lithosphere is weak (Audet & Buergmann
    # 2011, Nature Geoscience 4, 184, doi:10.1038/ngeo1080: elastic thickness > 100 km in cratons, < 40 km in
    # Phanerozoic belts and along most margins, tracking the mantle's velocity at 100 km; > 70% of shallow seismicity
    # and volcanism where it is < 40 km; Atlantic rifts along old belts, Buiter & Torsvik 2014): each edge's cost
    # is its length x the wiggle / its strength, the strength C's thermal lithosphere thickness over Earth's continental
    # mean (lithosphere.thickness_km / lith_ref_km, the mean of the edge's ends; 1 on oceanic nodes and without C) x the
    # same belt factor (1 - (w_a + w_b)/2): weak lithosphere is slow for both fronts, so they meet in it. Strength in
    # proportion to L is assumed (audit). Default 'weak' since 8 Nov (Rift Line Sweep, sweep-20261107-213619,
    # journal 95). 'chord' (seventy-second pass, journal 95): the line of a split across a continent no longer halves
    # its plate. A rift nucleates at a point of the continent and propagates both ways to the plate's free edge
    # (propagating rifts: Courtillot 1982, Tectonics 1, 239; Van Wijk & Blackman 2005, EPSL 229, 247); plate forces
    # act at its edges, so the cut through the nucleus that needs the least force (the cheapest by 'weak''s cost)
    # breaks first: a neck, a margin's young strip or an arc's rim can come off (most microcontinents and fragments
    # are rifted from margins, many beside subduction: van den Broek & Gaina 2020, Tectonics 39, e2020TC006063). The
    # nucleus is a random continental node; see events._chord_line. Ocean-only splits keep the 'weak' bisector. Default
    # 'chord' since 8 Nov (Chord Line Sweep, sweep-20261108-092844, journal 96). 'force' (seventy-third pass, journal
    # 96): the same nucleus and candidate cuts; the one that breaks is the one closest to failure, the opening force it
    # must transmit over its strength, not the weakest alone (a cut that trims a corner carries almost no force). The
    # force: the plate moving as one under its boundary forces and drag, as force_law 'torque' books them (slab pull,
    # suction, ridge push, basal and keel drag, slab resistance: the coefficients of its fit to Earth's plates), the
    # torque the cut must carry, about the pole that opens it. Neighbours' coupling (collisions) is left out (assumed).
    # Default 'force' since 8 Nov (Force Line Sweep, sweep-20261108-124109, journal 97)
    'rift_line': 'force',
    # the forces the split rule reads (pass 103, journal 139). False (as built): rift_line 'force' ranks and tests its
    # cuts by the boundary forces and drags alone, so a plate ringed by trenches it overrides (slab suction fitted to 0)
    # has no opening force and sheds only the cheapest corners ('chord'). True: the torque adds the basal traction of
    # the planet's own mantle flow on the plate (D's free-slip surface velocity, with flow_power 'measured' each degree
    # scaled with its topography to Earth's measured power and flow_placed's share; MantleFlow.placed_velocity) through
    # the existing basal and keel drag, C_b (1 + (keel - 1) c) v_flow, as basal_traction books it: a plate over the
    # divergent return flow of a slab girdle is pulled apart (Gurnis 1988, Nature 332, 695; Zhong et al. 2007, EPSL
    # 261, 551). Plate motion (force_law 'lengths') and the split rate are unchanged. Needs dyn_rule 'slabs'; no number
    # added. Default True since 22 Nov (pass 104, journal 140: the Rift Traction Sweep)
    'rift_traction': True,
    # K (sixty-fifth pass, journal 87): split_rule 'poisson' (above; split_rate_per_myr assumed) or 'earth': a plate's
    # splits that cross its continent happen at Earth's rifted-margin production since its supercontinent
    # (breakup.EARTH_RIFT_PRODUCTION: Mueller et al. 2019 age grids, continental edge beside floor <= 10 Myr old,
    # > 300 km from subduction zones; km of conjugate margin per Myr per Mkm^2 of continent, by time since the start
    # mapped onto Earth's 250 Ma ... 0): rate = production x the plate's continental area / the candidate split's
    # continental margin length (both sides), so the expected margin made per Myr is Earth's. Splits that cross only
    # ocean keep split_rate_per_myr. The run's start is a supercontinent like Pangea at 250 Ma. Default 'earth' since
    # 6 Nov (combo-05 of sweep-20261105-211423, journal 88)
    'split_rule': 'earth',
    # which Earth table split_rule 'earth' reads (pass 149, journal 207). 'all' (as built): breakup.EARTH_RIFT_PRODUCTION,
    # every reading of the instrument, so margin beside slow or long-lived spreading counts again in later bins while
    # a split books each km once. 'first': breakup.EARTH_RIFT_PRODUCTION_FIRST, each margin counted once (a node
    # carried back 10 Myr by pyGPlates' TopologicalModel through Mueller et al. 2019 that was not then beside floor
    # <= 10 Myr old): 71.5% of 'all' over 250 Myr. No number added: a measurement in place of a mismeasured one.
    # Default 'first' since 5 Dec (Rift Table Sweep, sweep-20261205-200937 / -204025, journal 207)
    'rift_table': 'first',
    # subduction initiation: ocean older than init_age_myr on a plate breaks away and converges on the rest
    'init_age_myr': 170., 'init_rate_per_myr': .004, 'init_speed_cm_yr': 3.,
    # where spontaneous initiation breaks a plate that carries continent (sixty-seventh pass, journal 89). 'margin' (as
    # built): the plate's whole ocean component holding the old floor breaks away, so the break follows the coast and a
    # trench is cut along an old passive margin (the oldest floor of a margin plate lies at the margin). Of the
    # Start Breakup Sweep's adopted arm's continental edge with margin age >= 50 Myr, 0.53 is within 300 km of a
    # boundary (Earth 0.21), the nearest boundary a trench at 0.56 of it. 'ocean': old floor welded to its plate's
    # continent (touching it) does not initiate; old floor apart from the continent breaks off where it meets the
    # plate's younger floor (as Izu-Bonin-Mariana's at a fracture zone). Earth: no unambiguous passive margin turned
    # convergent in the Cenozoic (Stern 2004, EPSL 226; Stern & Gerya 2018, Tectonophysics 746); old passive margins
    # are too strong to fail without outside forcing (Mueller & Phillips 1991, JGR 96). Plates without continent as
    # built in both. The draws are the same, so arms pair until the first skipped initiation. No new number.
    # 'ocean' adopted 7 Nov (pass 68, journal 90: the Initiation Site Sweep, sweep-20261107-094624, passes every veto)
    'init_site': 'ocean',
    'init_area_ref_mkm2': 2.,      # initiation rate scales with old-ocean area / this (capped at 5x)
    # suturing: two plates in continental collision along more than merge_contact_km for merge_after_myr in a row
    # become one plate (as India is joining Eurasia); the smaller plate's crust moves into the larger plate's frame
    'merge_contact_km': 1000., 'merge_after_myr': 40.,
    'merge_max_ratio': .35, 'merge_max_area_mkm2': 150.,   # docking: a smaller block onto a bigger one, size-capped
    # merge_hidden (pass 125, journal 178): the merging small plate's continental crust that lies under another plate
    # (suture crust, 32-41 km thick, almost all under the plate it merges into). 'drop' (as built): deleted with the
    # small plate, 101-118% of the ledger's merge loss on 1001-1006 (-0.03 ... -0.21 km^3/yr). 'stack': carried into
    # that plate's raster at its world position (stacked on continental crust, taking oceanic or empty nodes, as _weld).
    # 'stack' adopted 29 Nov (defect fix; Merge Hidden Sweep sweep-20261129-105918: every veto passes, the merge entry
    # +0.006 ... +0.028 km^3/yr; terrain within the seeds' spread)
    'merge_hidden': 'stack',
    # merge_weld (pass 156, journal 215): how the big plate's raster reads the small plate's crust in a merge. 'copy'
    # (as built): each big node over small's territory copies the nearest small node's column; small nodes read twice
    # are duplicated, unread ones lost, the seam fill copies whole columns, and hidden nodes the weld read are carried
    # again (seed 1001 at -21 Myr: +6.3% of the small plate's crust, -3.5% in the merge before). 'shares': pass 143's
    # conservative weld (events._merge_shares, spread_columns), which claim_rule 'coverage' always uses. 'shares' adopted
    # 7 Dec (defect fix; Merge Weld Sweep sweep-20261207-121816 / -131012: every veto passes, merges book 0)
    'merge_weld': 'shares',
    # plate pieces (item B-b, thirty-seventh pass). A plate's world territory can fall into separate pieces (a plate
    # growing inside another cuts its host in two; overrides at trenches); with 'shared' (as built) every piece keeps
    # the plate's one Euler pole, thousands of km away: 6-13% of the surface at 0 Myr, 35-53% of all boundary and half
    # the intra-oceanic trench (thirty-sixth pass). 'plates': on Earth a plate is one connected rigid piece of
    # lithosphere. A detached piece of at least piece_min_area_mkm2 becomes its own plate (the parent's Euler vector at
    # the split, then its own forces); a smaller one joins the plate around most of its edge, which keeps its motion
    # (microplate capture: the Monterey, Arguello and Magdalena microplates by the Pacific plate, Nicholson et al.
    # 1994); a piece with no interior node (a staircase crumb on a boundary, 1-5 nodes, 0.07% of the surface) is left.
    # 1 Mkm^2: Bird's (2003) 20 plates of at least 1 Mkm^2 hold 98% of Earth's surface; the 32 smaller ones (10 Mkm^2)
    # live in deforming zones the n = 217 grid barely resolves. Default 'plates' since the thirty-eighth pass
    # (sweep-20261025-220434: detached max 0.0018-0.0033 of the surface vs 0.06-0.095; volume -10.8% vs -12.5%)
    'piece_rule': 'plates', 'piece_min_area_mkm2': 1.,
    # sediment-filled ocean floor becomes continental crust (margin prisms, filled remnant basins), keeping its
    # elevation: oceanic nodes with more than basin_to_continent_sed_m of sediment, or any sediment above sea level
    'basin_to_continent_sed_m': 10000.,
    # off since step 8: the conversion set the new continental thickness to match the node's elevation, not its mass
    # (1 km of sediment could become ~30 km of crust); over 250 Myr it added continent over 12.8% of the surface,
    # thinned the mean continental crust from 38.5 to 34.9 km and hid a ~30% continental volume loss. Thick fills now
    # stay sediment on oceanic crust, as in the South Caspian or the Gulf of Mexico
    'basin_to_continent': False,
    # lateral spreading of continental crust (m^2/yr): kappa_normal everywhere, plus gravitational collapse of thick
    # (hot, weak) crust, crust_kappa * (exp((T - collapse_thick) / collapse_scale) - 1) up to collapse_max_factor x
    # crust_kappa, which keeps plateaus near ~70 km as Tibet and the Altiplano. Cold crust of normal thickness barely
    # flows: kappa_normal = 1000 erased all 100 km crustal structure within ~10 Myr (step 8 texture check).
    # kappa_normal 30 since 24 Oct (twentieth pass, sweep-20261024-143735: passes the elevation tests on 3 seeds):
    # kappa ~ rho_c g (1 - rho_c/rho_m) h^3 / (3 eta) for a 10 km lower-crust channel is ~40 m^2/yr at eta = 1e21 Pa s
    # (stable continental lower crust; 1000 is ~4e19, hot crust), and Earth's 180 Myr Atlantic margins survive,
    # which needs kappa << 125. At 1000 the flow thickened old passive margins by 5-10 km per 100 Myr
    'crust_kappa_normal_m2_yr': 30.,
    # R (journal 86): loss of the eclogitised lower crust. 'foundering': continental crust thicker than eclogite_thick_m
    # loses its excess with time constant eclogite_tau_myr (the root below the eclogite depth sinks into the mantle;
    # volume removed, booked as eclogite_foundered_m3). 65 km: mafic crust crosses the mantle's density at ~60-70 km,
    # ~2 GPa (Chapman et al. 2019; neutral buoyancy ~65 km); 10 Myr: an eclogitised root founders within ~3-15 Myr
    # of forming (Krystopowicz & Currie 2013). Earth's delamination flux ~1.1 km^3/yr (Clift et al. 2009) is a check,
    # not a target. 'none' reproduces earlier runs (no sink for thick crust: without the collapse flow, columns reach
    # 90-115 km and peaks 12-20 km on every seed of combo-01 of sweep-20261101-191306). Default 'foundering' since 6 Nov
    # (combo-05 of sweep-20261105-211423, journal 88)
    'eclogite_rule': 'foundering', 'eclogite_thick_m': 65000., 'eclogite_tau_myr': 10.,
    # deep-crust densification (seventy-sixth pass, journal 100; planet_tectonics.deep_crust). 'uniform' (as built):
    # the crust has one density at every depth, so a 60 km root is as buoyant per km as 35 km crust until it founders
    # at eclogite_thick_m. 'pressure': the deepest lower_crust_share of the crystalline crust (CRUST1.0 types: 0.324 at
    # 2,947 kg/m^3, measured, the same in every thickness bin) gains density linearly in pressure from
    # rho_lower_crust at densify_start_gpa (garnet in, gabbro -> garnet granulite, Green & Ringwood 1967) to
    # rho_mantle at densify_neutral_gpa (Chapman et al. 2019, as eclogite_rule), held beyond. Equilibrium assumed
    # (dry granulite can stay metastable): the upper bound. A load, not a volume change
    # Default 'pressure' since the Deep Crust Sweep (sweep-20261108-170150, seventy-seventh pass, journal 101: every veto
    # passes; highest node 7,370 -> 6,124 m, C1 -109 -> -202 m)
    'crust_density_rule': 'pressure', 'lower_crust_share': .324, 'rho_lower_crust': 2947.,
    'densify_start_gpa': 1.0, 'densify_neutral_gpa': 2.0,
    # where a collision's volume goes (journal 86). 'node' (as built): all of it onto the receiving world node, so
    # collided crust piles on one node (+10-40 km of crust per Myr at 46 km cells); only the collapse flow spread it,
    # and without that flow columns reach 90-115 km and peaks 12-20 km. 'earth': spread over the receiving plate's
    # continental crust by distance from the receiving node with Earth's measured kernel, the volume rate of crustal
    # thickening by distance from Bird's (2003) CCB steps today (GSRM v2.1 areal shortening on continental crust, > 300
    # km from subduction zones; crust_kernels.COLLISION_KERNEL): half within ~290 km, 90% within ~1,200 km. Default
    # 'earth' since 6 Nov (combo-05 of sweep-20261105-211423, journal 88)
    'collision_spread': 'earth',
    'crust_kappa_m2_yr': 1000.,
    'collapse_thick_m': 45000.,
    'collapse_scale_m': 6000.,
    'collapse_max_factor': 200.,
    # the thick tail (eighty-fourth pass, journal 109; planet_tectonics.crust_flow): how the crust flows above
    # kappa_normal. Default 'rey' since 15 Nov (Thick Tail Sweep, sweep-20261114-210918, journal 110; 'fitted'
    # before). 'fitted' (as built): the collapse term above (crust_kappa_m2_yr, collapse_thick_m,
    # collapse_scale_m, collapse_max_factor; tuned to Tibet's plateau, fitted). 'channel' / 'sheet': the flow the crust's
    # rheology gives, in place of those four numbers: a steady geotherm from T and C's L (heat production in the felsic
    # crust flow_heat_upper_w_m3 and in the lower crust flow_heat_lower_w_m3, Hasterok & Chapman 2011; the LAB at
    # flow_t_lab_c, the 1,175 C isotherm Hoggard et al. 2020 map as L; conductivities assumed), dislocation creep of wet
    # quartzite above (Gleason & Tullis 1995, melt-free: A MPa^-n s^-1, n, Q J/mol) and wet anorthite in the lower crust
    # (Rybacki & Dresen 2000), driven by the isostatic surface slope. 'channel': fixed boundary (zero velocity at the
    # surface and the Moho); 'sheet': free boundary (the crust spreads from its surface down), Rey et al. 2001's two
    # modes. 'rey': fixed within flow_pinned_km of active convergence (half of Earth's collisional thickening lies within
    # 290 km of the boundary: crust_kernels.COLLISION_KERNEL), free elsewhere. flow_kappa_max_m2_yr: numerical ceiling
    # (today's collapse ceiling; relaxes a 300 km edge in ~0.5 Myr)
    'crust_flow_rule': 'rey',
    'flow_heat_upper_w_m3': 1.0e-6, 'flow_heat_lower_w_m3': 0.4e-6, 'flow_k_crust': 2.5, 'flow_k_mantle': 3.0,
    'flow_t_surface_c': 10., 'flow_t_lab_c': 1175.,
    'flow_law_upper': (1.1e-4, 4., 223e3), 'flow_law_lower': (10**2.6, 3., 356e3),
    'flow_kappa_max_m2_yr': 2e5,
    'flow_pinned_km': 290.,
    # numerical: edges above flow_kappa_split_m2_yr take their own substeps inside steps of at most flow_split_step_myr
    # (crust_flow.hot_subcycle; on a bumpy n = 217 state as close to a 10x finer explicit run as the plain explicit step)
    'flow_kappa_split_m2_yr': 2e3, 'flow_split_step_myr': .1,
    # 'column' reduces the driving slope by the pressure-dependent mass gradient of bare crust (journal 226).
    'flow_slope': 'uniform',
    # flow_geotherm (pass 163, journal 224): the temperature the crust flow reads. 'steady' (as built): the steady
    # geotherm of the column's T and L, which crust_flow's own note calls the upper bound. 'transient': thickening by
    # shortening stretches the column's geotherm (pure shear: the rock keeps its temperature as it is carried down;
    # England & Thompson 1984), and the column warms back to the steady geotherm by conduction. Each continental node
    # carries `cold` (m, 0 <= cold <= T): the thickness collision volume and margin shortening added that has not yet
    # warmed; the flow reads the steady geotherm of the column before that thickening (crust T - cold, lithosphere
    # L (T - cold) / T) stretched to T. cold decays as exp(-t / tau), tau = L^2 / (pi^2 kappa_thermal), the slowest
    # conductive mode of the lithosphere with fixed surface and base (L from C; ~70 Myr at 150 km); kappa_thermal
    # 1e-6 m^2/s (Turcotte & Schubert). Crust flowing or eroding keeps its node's cold share. Built, off until its sweep
    'flow_geotherm': 'steady', 'flow_kappa_thermal_m2_s': 1e-6,
    # collapse past the continent edge (seventeenth pass): the collapse part of the crust flow (crust thicker than
    # collapse_thick_m) may also cross the coastline into oceanic nodes of the same plate that are not on a plate
    # boundary, volume-conserving; such nodes become continental crust through the arc rule (arc_to_continent_thick_m).
    # On Earth thick orogens collapse and extend, adding continental area (Basin and Range, Aegean); before this, crust
    # flow stopped at the coastline, so collisions only ever removed continental area. Normal-thickness crust does not
    # cross (cold crust is strong). Default False until the 3-seed sweep decides
    'collapse_edge': False,
    # thickness of the supercontinent's crust at the start (twenty-fourth pass). 'assumed' (until now): 37.5 km + 2 km
    # beyond 300 km from old sutures + 4 km near them + a +-1.5 km field (interior p50 39.2-40.1 km, p10-p90 3-4 km
    # wide); it survives 250 Myr almost untouched (95-99% of the present interior, twenty-third pass). 'earth': the
    # same field quantile-mapped onto Earth's stable continental crust (EARTH_STABLE_CRUST_KM: CRUST1.0 crystalline
    # thickness of Precambrian and platform crust types more than 500 km from plate boundaries, p10 / 50 / 90 =
    # 32.9 / 38.2 / 43.0 km), keeping its spatial structure (thicker near old sutures); the thinned rim at the coast
    # as before. Default 'earth' since the interior sweep (sweep-20261024-193840, twenty-fifth pass; 'assumed' before)
    'start_crust': 'earth',
    # sediment on the start (eighty-ninth pass, journal 115). 'none' (as before): the supercontinent and its ocean
    # carry no sediment, while Earth's continents hold 320 Mkm^3 (bulk) and its floor ~190 (journal 108 sec. 3).
    # 'continent': the supercontinent carries the cover of the same Earth domain its crust is mapped onto
    # (EARTH_STABLE_SED_BULK_M: CRUST1.0 sedthk on Precambrian and platform crust > 500 km from Bird's boundaries,
    # p25 / 50 / 75 / 90 = 100 / 600 / 1,810 / 3,800 m bulk, mean 1,331 m), placed by a Gaussian copula: Earth's
    # rank correlation with the crystalline crust (EARTH_STABLE_SED_RHO -0.31, thin crust under thick cover) and for the
    # rest a random field whose correlation with distance is Earth's cover's on that domain (EARTH_STABLE_SED_FIELD:
    # 0.84 / 0.70 / 0.50 / 0.34 / 0.21 at 0-100 / -200 / -400 / -600 / -1,000 km), drawn from its own stream (seed, 9),
    # so the start's crust, plates and poles are unchanged; set before the rim is thinned, and turned into solid
    # thickness by the continental compaction law. 'all': the same, and the start's ocean floor carries the pelagic
    # rain of its own age (pelagic_m_myr x age). No fitted number. 'all' adopted 17 Nov (ninetieth pass, journal 116:
    # the Start Sediment Sweep, sweep-20261117-195758; every veto passes; land p50 503 -> 456 m, the continents' share
    # under the datum 0.34 -> 0.31, sediment on land above the sea 88 -> 107 Mkm^3 against Earth's 176)
    'start_sediment': 'all',
    # where the start's cover lies (ninety-sixth pass, journal 129). 'copula' (as built): Earth's stable-cover
    # distribution by a Gaussian copula of the crust (EARTH_STABLE_SED_RHO) and a random field, blind to the start's
    # surface: the supercontinent's lows begin starved (the cover's partial rank correlation with the bare level, given
    # the crust, +0.20 at -250 Myr against Earth's -0.76; precheck-p96-spread/cover_accommodation.py). 'accommodation':
    # the copula of the crust and the start's bare level (the column without its cover: Airy line of the crust before
    # the rim is thinned, C's term of its lithosphere age, the air-loaded dynamic topography at the start), with
    # Earth's correlations of the cover with both on its stable domain (EARTH_STABLE_SED_BARE) and the start's own
    # correlation between them; the rest is the same random field. Sediment lies where its column has room for it. The
    # distribution, the volume and every other draw of the start are unchanged. No fitted number. With start_sediment
    # 'none' there is no cover and the rule is moot. 'accommodation' adopted 20 Nov (ninety-seventh pass, journal 130: the Start Cover Sweep,
    # sweep-20261120-212152; every veto passes; the continents under the datum 0.245 -> 0.197, the drowned band
    # -1,000 ... -200 m 7.9 -> 6.6% of the surface, land 26.0 -> 26.6%, land p50 469 -> 522 m)
    'start_cover': 'accommodation',
    # the start's plate geometry (thirty-eighth pass). 'voronoi' (as built): plates are Voronoi cells of the whole
    # sphere, n_cont_plates seeded inside the supercontinent, so its plates reach into the ocean and its coast is a
    # passive margin inside plates (continental-side trench at -250 Myr 0.2-0.7k km); a closed sphere consumes what it
    # opens, so all closing is ocean-ocean (intra-oceanic trench 33-38k km at the start, 0.40 of the ocean-ocean
    # boundary; Earth 20.8k, 0.14; thirty-seventh pass). 'coast': the same seeds grow only within their own domain
    # (continental plates end at the coast, oceanic plates fill the ocean), so the supercontinent's rim is a plate
    # boundary all round and its type follows from the motions (the continental plates move away from the centre, as
    # before): converging stretches subduct ocean under the continent, diverging ones open new ocean that joins the
    # continental plate (a passive margin). Pangea was ringed by subduction along its Panthalassa side (the Terra
    # Australis orogen, ~18,000 km, Cawood 2005; the circum-Pangea subduction girdle, Collins 2003), with passive
    # margins mainly on the opening Tethys side. An ocean (or continent) component without a seed gets its own plate.
    # No new number
    'start_plates': 'coast',
    # the oceanic start plates' motion (thirty-eighth pass). 'random' (as built): random poles, 3-7 cm/yr; the force
    # law turns them over tau_axis_myr. 'forces': each oceanic start plate gets the speed and pole the plate layer's own
    # force law (_driving, fully relaxed) gives on the start's geometry, with the slabs Pangea had: ocean nodes on the
    # coast are trench (the subduction ring; meaningful with start_plates 'coast') and ocean-ocean boundaries ridges
    # (as the start's age field has them). Continental plates keep their dispersal motion. No new number
    'start_poles': 'forces',
    # the start's breakup (sixty-sixth pass, journal 88). 'dispersal' (as built): the supercontinent lies on
    # n_cont_plates continental plates, each moving away from its centre (2-4 cm/yr), so it rifts apart from the first
    # step: 2,300-4,200 km/Myr of rifted margin over -240 ... -200 Myr on every arm of sweep-20261105-211423, where
    # Earth made 0-1,000 (Pangea whole, 250-170 Ma; breakup.EARTH_RIFT_PRODUCTION); and 10-12% of the supercontinent
    # lies on oceanic plates whose Voronoi cells reach past its coast. 'whole': the whole supercontinent and the
    # continental plates' cells are one plate (Pangea moved as one; its internal boundaries were sutures, not plate
    # boundaries), drawn from the same seeds and numbers, with a random pole at the continental plates' 2-4 cm/yr; it
    # breaks only where the split rule splits it (with split_rule 'earth', at Earth's breakup history). No new number.
    # Defaults 'whole', start_plates 'coast', start_poles 'forces' since 6 Nov (combo-04 of sweep-20261106-211658,
    # journal 89: S1 198 km/Myr over -240 ... -200 Myr, volume -0.8%, label-free area 0.357)
    'start_breakup': 'whole',
    'v_min_cm_yr': 1.5, 'v_slab_cm_yr': 9.,  # plate speed without / with a full slab
    'slab_ref_km': 6000.,          # trench length giving the full slab-pull speed
    'v_ridge_cm_yr': 1.5,          # extra speed from ridge push with ridge_ref_km of ridge
    'ridge_ref_km': 8000.,
    'ridge_torque': .3,            # weight of a ridge node relative to a trench node in turning the pole
    'cont_drag': .3,               # speed factor (1 - cont_drag * continental fraction)
    'collision_ref_km': 1500.,     # collision length that halves the target speed
    'tau_speed_myr': 10., 'tau_axis_myr': 20.,
    # the force law (forty-third pass). 'lengths' (as built): the target speed from the plate's trench, ridge and
    # collision lengths (v_min_cm_yr ... collision_ref_km above) and the pole turned toward the normalised pull, so a
    # plate whose pulls cancel still moves at its full target and every plate moves at least v_min_cm_yr. 'torque':
    # the angular velocities that balance the torques on all plates at once (Forsyth & Uyeda 1975; MotionMixin.
    # _torque_omega): slab pull at trench nodes, ridge push at oceanic ridge nodes, against basal drag (thicker under
    # continental keels) and slab resistance; the plates' angular velocities relax toward it over tau_speed_myr.
    # Coefficients: ridge push from half-space cooling (Turcotte & Schubert 2014 eq. 6.405, ~80-100 Myr lithosphere);
    # the rest fitted to Earth's plate motions on Bird's (2003) boundaries inside literature ranges
    # (planet_reviews.force_balance_earth; variance reduction 0.67, slab-less plates 0.7-2.7 cm/yr). The fitted slab
    # suction and convergent coupling are zero (coupling locks Earth's CCB / OCB: closing p50 1-2 mm/yr against 7-13)
    'force_law': 'lengths',
    'basal_drag_pa_s_m': 1.7e15,   # eta/h of the asthenosphere (2.5e20 Pa s over 150 km)
    'keel_drag_factor': 3.4,       # basal drag under continental crust / under oceanic
    'slab_pull_n_m': 5e13,         # gross slab pull per km of trench (the fit's upper bound: Schellart 2004 2-4e13)
    'slab_terminal_cm_yr': 8.4,    # slab pull / slab resistance: the speed of a plate pulled by its slab alone
    'ridge_push_n_m': 3e12,
    'slab_suction_frac': 0.,       # suction on the overriding plate, x slab pull (fitted 0)
    'convergent_coupling': 0.,     # resistance at collision / slab-less convergence, x slab resistance (fitted off)
    'boundary_min_mm_yr': 5.,      # below this, a boundary is a transform
    # boundary normal used to type boundaries (thirty-third pass). 'node' (as built): each node is typed by the one
    # neighbour on another plate with the largest normal rate, so the normal is a grid direction; on the grid's
    # staircase a transform that does not follow the grid shows normal rates of ~0.7 v against ~0.7 v of shear and is
    # typed ridge on one step and collision or subduction on the next (pure transforms on 12 random great circles:
    # median 30% of nodes typed transform, min 0%, at n = 48 and 217; a run's transforms 11% of node-typed boundary vs
    # 36% of contour-typed length, scripts/boundary_lengths). 'ring': the normal toward a neighbouring plate b is the
    # tangent direction of the sum over the node's two-ring of (x_k - x_i) (+1 on b, -1 on its own plate), the local
    # line's normal (96-100% typed transform on the same test). No new number. Default 'ring' since the thirty-fourth
    # pass (sweep-20261025-170555: its control passes the gates and guards on 3 seeds, node typing failed the elevation
    # tests on 2 of 3 with young-ocean offsets -356 / -307 m); 'node' reproduces the runs before it step by step
    'boundary_normal': 'ring',
    # boundary_length (pass 154, journal 212): what force_law 'lengths' reads as a plate's trench, ridge and collision
    # length. 'nodes' (as built): its own boundary nodes of that type x h / 2, which is not a length (journal 211: 0.54 of
    # Bird's trench on Earth's own plates; one side's nodes overstate a line by 1.32 on Earth's rasterized boundaries and
    # 1.57-1.78 on the model's rougher ones, and the halving assumes nodes on both sides). 'contour': the smoothed
    # contour length of its boundary beside its own nodes of that type (planet_grid.contour.plate_lengths; synthetic
    # caps and bands within 0.7% of their true length, tests/test_contour_lengths.py). No new number. Default 'contour'
    # since 5 Dec (defect fix; Boundary Length Sweep sweep-20261205-214527 / -221525: every veto passes on both sets)
    'boundary_length': 'contour',
    'hidden_steps': 3,             # overlapped crust is consumed only after this many steps under another plate
    # isolated_hidden (pass 126, journal 179): a node due for consumption whose every raster neighbour is set and stays
    # set. 'consume' (as built): consumed (booked out, mostly as collision volume) and refilled at once from a neighbour
    # by plate_holes, counting its crust twice (0.88 of the 'holes' entry, +0.18 ... +0.37 km^3/yr on 1001-1006).
    # 'keep': it keeps its column until a neighbour is consumed or unset. 'keep' adopted 29 Nov (defect fix; Isolated
    # Hidden Sweep sweep-20261129-132032: every veto passes, the holes entry -88%; one-cell islands +36, the next problem)
    'isolated_hidden': 'keep',
    # how a step's world increments return to the plate rasters (pass 107, journal 144; the trace of passes 105-106,
    # journal 143). 'read' (as built): each world node's increment goes to the plate node it read (the mean when two
    # world nodes read one), so the plate nodes no world node reads (~7% of continental nodes per step at n = 217) miss
    # that step's erosion and deposition; the next composition shows them as one-cell holes and land-water crossings,
    # which the next erosion mostly repairs. 'conservative': every live plate node the plate still owns gets the
    # increment of the world location over it (the forward map, plate node -> nearest world node, the inverse of the
    # composition's lookup; the design of journal 143 sec. 4). 'matched': each plate node a world node reads keeps that
    # reader's increment (the nearest reader when several read it), so a world node finds its own change on the
    # material it read next step, and the live owned nodes no world node reads take the increment of a reader displaced
    # from a shared node (the nearest within the world node over them and its eight neighbours), else of the world node
    # over them. Both conserve each plate's increment volume (gains and losses of thickness, sediment and rock each
    # rescaled to the world volume of the nodes the plate owns). Collision volume, conversions' ledgers and new crust
    # as 'read'; orogeny marks, thermal-age changes and arcs turned continental follow the same pairs. No new number
    'return_transfer': 'read',
    # how the composition reads the plate rasters (pass 107, journal 144). 'nearest' (as built): each world node reads
    # the plate node nearest it in the owner's frame, so where the rotated grid crowds, two world nodes read one plate
    # node (and the plate node next to it is read by none): that node is shown twice, and the transfer can store only
    # one value for the two. 'matched': ownership as 'nearest'; then a world node that shares its plate node with a
    # nearer world node of the same plate reads the nearest unread live node of that plate among the shared node's
    # eight neighbours (two passes), so the read is one to one wherever a free neighbour exists. No new number
    'compose_map': 'nearest',
    # how values move between the world grid and the rotated plate rasters (pass 108, journal 145; the floor's second
    # trace: the composition's per-step jump is the plate rasters' departure from the world, not the resampling of the
    # world's own surface). 'nearest' (as built): the composition copies the plate node nearest each world node's
    # position in the owner's frame, and a step's increments go back to the plate nodes read (return_transfer).
    # 'tent': the composition interpolates crust thickness, sediment, rock, thermal age and formation age from the
    # nearest plate node and its eight neighbours of the same crust type, each weighted linearly along its own direction
    # (1 - |q - p_c| / |p_c - p_0|, the nearest node 1 - |q - p_0| / its shortest axis spacing; normalised, so exact at
    # the nodes and a partition of unity); the crust type and the orogeny age stay the nearest node's. The per-area
    # increments (thickness, sediment, rock) go back by the same weights, material-aware (pass 112, journal 153): each
    # world increment split into gain and loss before mixing; gains as the weighted mean of those that reach a plate
    # node; a cell's loss debited from its contributors by weight x their material above the floor (oceanic basement
    # keeps ocean_thick_m, the forearc law's floor; all else 0), so no node goes below its floor; a live owned node no
    # weight reaches takes the world node over it where the crust type agrees, its loss cut to its material. Each
    # plate's gains and its losses per crust type (world nodes typed by the crust they read) are closed to the world's
    # by rescaling only the nodes that took them (pass 109's uniform offset moved untouched basement); a loss beyond a
    # node's material is booked in erosion_totals['return_shortfall_<field>_m3'], an unplaceable gain in
    # ['return_unplaced_<field>_m3']. The clamp at zero after the return stays as a guard, booked in
    # ['return_thick_clamped_m3'] (zero on every pass-112 trace).
    # Collision volume, orogeny marks, thermal-age changes and arcs as 'read'. Needs return_transfer 'read'.
    # 'overlap': first-order conservative remapping, the same paths with the weights of each world cell's overlap with
    # the plate cells (the cell sampled at its node and at the points a third of the way to its eight neighbours, each
    # read from its nearest plate node of the crust type, 1/9 each; the return weights are those overlaps in area, so a
    # plate cell takes the area mean of the increments over it). 'tent' lets a plate node that one world node barely
    # reaches take that node's whole increment (its weights do not sum to one per plate node), which roughens the plate
    # rasters step by step (pass 108's trace). No new number
    # Default 'overlap' since pass 112 (journal 153; Transfer Sweep, with rift_area 'plates', the material-aware return:
    # every veto on both seed sets, the oceanic basement never below 7 km; adopted as a numerics fix; its frozen terrain
    # prediction failed on the land fraction, -2.4 points on 2001-2006, so no terrain claim)
    'remap_rule': 'overlap',
    # Which plates claim a world node (pass 141, journal 198). 'nearest': a plate claims the nodes whose nearest node
    # in its rotated frame is in its mask; along any boundary with tangential slip the two masks' staircases alias
    # (journal 197: an oblique sliding boundary leaves 0.16-0.21 Mkm^2 of age-zero gaps and as much overlap per step,
    # at any slip; co-rotating plates consume a little). 'coverage': each plate's coverage of a cell is the share of
    # its nine 'overlap' sample points in its mask; a cell is new crust only where more than half of it is on no plate,
    # contested only where more than half of it is under two, else owned by the plate covering most of it; and a
    # plate node is hidden only if no world node its own plate owns read it. No number (one half: more than not).
    'claim_rule': 'nearest',
    # How the composition reads the lithosphere's thermal age under remap_rule 'tent' / 'overlap' (pass 114, journal
    # 159). 'remap' (as built, pass 108): the weighted mean over the nine sample points, in age space; every world
    # node whose age changes this step (stretching, thickening, resets) then writes that mixed value back to its
    # nearest plate node, so the parcel takes its neighbourhood's mean age with the event's change. L is far from
    # linear in age, and the repeated write-backs ratchet the continent's mean L: +60.8 km over 250 Myr, six of six
    # development seeds (pass 113, journal 158). 'nearest': the thermal age is read at the nearest plate node of the
    # owner (as the crust type and the orogeny age already are; as remap_rule 'nearest' reads it), so the write-back
    # returns the parcel's own age plus the event's change and mixing is zero by construction. Thickness, sediment,
    # rock and formation age keep the remap. No effect under remap_rule 'nearest'. No new number
    # Default 'nearest' since pass 115 (journals 159-161; Thermal Read Sweep sweep-20261128-125543 / -134224): every
    # veto on both seed sets once the basement check counts only unbooked thinning (user, 28 Nov); a defect fix, no
    # terrain claim (its frozen prediction failed on crossings and the shore step)
    'therm_read': 'nearest',
    # C, the continental lithosphere's thermal state (fifty-sixth pass, journal 78; planet_tectonics.lithosphere).
    # 'none' (as before): continents stand on the Airy line of their crust and sediment. 'thermal_age': each continental
    # node's tectonothermal age (carried with the plates; start ages from Earth's CRUST1.0 types, reset by collision
    # contacts, continental arcs over converging trenches and new continental crust, thinned with the crust by
    # stretching) sets L = lith_L0_km + lith_rate_km_myr t (Artemieva 2006, TC1), and the mantle lithosphere's density
    # excess lith_drho_kg_m3 (Lamb et al. 2020: 20-40 kg/m^3) moves the surface by -(drho / rho_mantle)(L - lith_ref_km)
    # (locally compensated; water-loaded under the sea). lith_ref_km: Earth's continental area mean of L from the same
    # age map (lithosphere.EARTH_LITH_REF_KM). Earth's coast-to-interior fall below the Airy line is 773 m (journal 77);
    # no fitted number. Default 'thermal_age' since the sixty-ninth pass (journal 92; Craton Lithosphere Sweep
    # sweep-20261107-144712: passes every veto with the elevation gate reading C's term in the column's own level)
    'lithosphere': 'thermal_age',
    # C's term under the sea (pass 137, journal 194; lithosphere.water_loaded_term). 'whole' (as built): the whole term
    # is water-loaded (x rho_m / (rho_m - rho_w)) where the dry result lies below the sea, so the law jumps 0.45 |dl| at
    # the shore (pass 136, journal 193: most of the land and water one more solve flips). 'below': only the part of the
    # motion below the sea is water-loaded (local isostasy with the water depth's own load): the same away from the
    # shore, continuous across it. No number. 'below' adopted 7 Dec (pass 156, journal 216; Merge Weld Sweep
    # sweep-20261207-121816 / -131012 on merge_weld 'shares': every veto passes on both sets; holes -36 / -55, shore
    # step -61 / -76 m)
    'thermal_water_rule': 'below',
    # C at collisions (seventy-seventh pass, journal 101). 'reset' (as built, journal 78): a collision contact resets the
    # lithosphere's thermal age to 0 (L = lith_L0_km, thin and buoyant), so the thickest crust sits on the thinnest
    # lithosphere (pressure arm, 0 Myr: crust 45-55 km on L p50 105 km, 35-45 km on 134; L and crust thickness
    # uncorrelated, r 0.04). 'thicken': pure shear, the mirror of the stretching rule: where collision thickens the
    # crust by T_after / T_before the lithosphere thickens by the same factor (its thermal age taking the thickness),
    # with no reset; the continental arc belt still resets (hot). Earth (Lamb et al. 2020, ds02: continental means
    # of Priestley & McKenzie 2016 lithosphere on CRUST1.0 crust): L rises 6.7-7.4 km per km of crust, thin-crust
    # regions 80-92 km, thick-crust interiors 170-192 km (Eurasia, with Tibet, 188)
    # Default 'thicken' since the Collision Lithosphere Sweep (sweep-20261109-204334, seventy-ninth pass, journal 103:
    # every veto passes; land p50 -61 m, C1 -202 -> -337 m, in Earth's band; dL/dT 0.24 -> 1.21 km per km)
    # 'material': apply pure shear once on the receiving plate with its actual collision credit. Its thermal and
    # crystalline increments appear in the same composition. 'thicken' applies the thermal increment a step earlier.
    'collision_lithosphere': 'thicken',
    # 'thicken' holds L at lith_max_km (convective removal of lithosphere thickened past the thickest stable root,
    # Houseman et al. 1981; C's own law at the oldest crust, 3.6 Ga: 93.6 + 0.04 * 3600) and resets it where
    # eclogite_rule founders a root (delamination: asthenosphere replaces the root; Krystopowicz & Currie 2013).
    # Without them it ratchets without bound (journal 101: the first Collision Lithosphere Sweep)
    'lith_max_km': 237.6,
    'lith_L0_km': 93.6, 'lith_rate_km_myr': .04, 'lith_drho_kg_m3': 30., 'lith_ref_km': 130.67,
    # C's frame (eightieth pass, journal 104; lithosphere module text). 'artemieva' (as built): the four lith_ keys
    # above, Artemieva's thermal-age L with Lamb's central drho 30. 'lamb': L by tectonothermal age measured from
    # Hoggard et al. 2020's seismic lithosphere (SL2013sv) on Earth's own ages, crust <= 45 km, monotone (94 km at
    # 33 Ma, 112 at 100 Ma, 114 to 770 Ma, 165 at 1.5 Ga, 178 for cratons), drho from Lamb's k (10.753 m per km x
    # rho_mantle: 35.5 kg/m^3; Lamb derived it with seismic L), reference 130.68 km and top 177.74 km from the same
    # table; the lith_ keys above are then unused. No fitted number. Default 'lamb' since the Lithosphere Frame Sweep
    # (sweep-20261109-222925, eighty-first pass, journal 105: every veto passes; land p50 1,165 -> 1,043 m, crust
    # > 45 km 0.212 -> 0.157, continental area 0.349 -> 0.360; the column 728 -> 713 m)
    'lith_frame': 'lamb',
    # C at the start (eighty-first pass, journal 105). 'distance' (as built, journal 78): start ages from Earth's table
    # by distance from the continent's edge, within a distance bin by the craton's age rank alone, so the start's L
    # does not follow its crust (lamb arm, -250 Myr: L 137 / 137 / 141 / 138 km on crust 25-30 ... 40-45 km; Earth's
    # seismic L 97 / 107 / 143 / 158). 'crust': within a distance bin the age quantile is a Gaussian copula of the
    # start's own crust rank and the craton rank, z = rho z_crust + sqrt(1 - rho^2) z_craton, rho Earth's correlation
    # of the normal scores of crust and Hoggard et al. 2020's SL2013sv L in that bin (lithosphere.EARTH_START_RHO,
    # 0.05 at the edge to 0.37 at 500-800 km, 0.10 beyond 1,000 km); rho 0 is 'distance'. No fitted number.
    # Default 'crust' since the L-T Link Sweep (sweep-20261112-203456, eighty-second pass, journal 107: every veto
    # passes on crust / shorten; scored: land p50 +6 m (sd 171 between seeds), the sea -7 m, dL/dT 0.83 -> 0.76)
    'start_lithosphere': 'crust',
    # C in the continental arc belt (eighty-first pass, journal 105). 'reset' (as built, journal 78): every belt node
    # (continental, 30-270 km behind a converging trench) is reset to thermal age 0 every step, while margin shortening
    # thickens its crust: young lithosphere under crust > 45 km is 97 km (lamb arm, 0 Myr; 24% of the thick crust,
    # half of it reset within the last Myr). Earth (SL2013sv, Cenozoic CRUST1.0 classes): arcs on thin crust stand on
    # thin lithosphere (continental arcs 72 / 99 km), shortened arc crust on thick (Andes, crust 45-55 km 166, 55-80
    # km 202, perhaps part slab; Tibet 158 / 196; the Cordillera's back-arc 79 / 119 on 35-45 / 45-55 km).
    # 'shorten': a belt node that margin shortening thickens this step keeps its lithosphere and thickens it by pure
    # shear, L -> L (T + dT) / T (lithosphere.thickened_therm, bounded at the frame's top), as collisions do under
    # collision_lithosphere 'thicken'; belt nodes not shortened are reset by the arc as before. Carried by the plate's
    # own thermal age (no memory of the belt: the belt is set on world nodes each step). Default 'shorten' since the
    # L-T Link Sweep (eighty-second pass, journal 107, by its rule); it acts on ~9% of belt node-steps and leaves the
    # young lithosphere under crust > 45 km at 97 km (the arc reset's form, open)
    'belt_lithosphere': 'shorten',
}



RIDGE, SUBDUCTION, COLLISION, TRANSFORM = 1, 2, 3, 4
CONVERGENT = 5                     # convergent without a slab yet (subduction_initiation 'convergence'; Bird's OCB)



# Earth's stable continental crust (start_crust 'earth'): crystalline thickness (CRUST1.0 crsthk - sedthk, Laske et
# al. 2013) of Precambrian and platform crust types (D-, E-, F-, G1, G2, H1, H2, I1, I2) more than 500 km from Bird's
# (2003) plate boundaries, area-weighted on the n = 217 graph, at the quantiles EARTH_STABLE_CRUST_Q (twenty-fourth
# pass; tests/test_plates.py recomputes it)
EARTH_STABLE_CRUST_Q = (.01, .05, .10, .15, .20, .25, .30, .35, .40, .45, .50, .55, .60, .65, .70, .75, .80, .85, .90, .95, .99)


EARTH_STABLE_CRUST_Q = (.01, .05, .10, .15, .20, .25, .30, .35, .40, .45, .50, .55, .60, .65, .70, .75, .80, .85, .90, .95, .99)
EARTH_STABLE_CRUST_KM = (25.65, 30.54, 32.91, 34.36, 35.2, 35.9, 36.43, 36.9, 37.19, 37.7, 38.17, 38.7, 38.99, 39.44,
                         39.99, 40.51, 41.02, 42.0, 43.0, 44.9, 48.79)
# Earth's sediment on that domain (start_sediment; eighty-ninth pass, journal 115; tests/test_start_sediment.py
# recomputes them): CRUST1.0 sedthk (bulk, m) at the quantiles EARTH_STABLE_CRUST_Q; the area-weighted correlation of
# the normal scores of sediment and crystalline crust; the random field (lmax, slope) whose correlation with distance
# matches the cover's (normal scores, 4,000 nodes; sum of squared misfit over seven distance bins 0.017)
EARTH_STABLE_SED_BULK_M = (0., 0., 0., 10., 10., 100., 200., 200., 300., 410., 600., 700., 900., 1000., 1500., 1810., 2300.,
                           3000., 3800., 5100., 9000.)
EARTH_STABLE_SED_RHO = -0.309
# start_cover 'accommodation' (ninety-sixth pass, journal 129; tests/test_start_cover.py recomputes them): on the same
# domain without the ice sheets (whose surface is not the column's), the area-weighted correlations of the cover's
# normal scores with the crystalline crust's and with the bare level's, b = ETOPO z - S (1 - rho_sediment /
# rho_mantle) (bulk S; b keeps Earth's C, dynamic topography and residual): (r(S, Tc), r(S, b)); r(Tc, b) is +0.405
EARTH_STABLE_SED_BARE = (-0.333, -0.787)
EARTH_STABLE_SED_FIELD = (100, 1.5)
# Earth's back-arc band (backarc_extension; ninety-second pass, journal 119): the excess of Earth's thin continental
# crust (CRUST1.0 total 20-30 km, non-oceanic, ice-free) over its share beyond 1,500 km of subduction, by distance to
# Bird 2003's nearest subduction step, in 100 km bins starting at BACKARC_PROFILE_KM (share of the whole excess);
# the bins below 200 km (forearc and arc) are left out. outputs/planet-calibration/precheck-p92-backarc/thin_by_trench.txt
BACKARC_PROFILE_KM = (200., 300., 400., 500., 600., 700., 800., 900., 1000., 1100., 1200., 1300., 1400., 1500.)
BACKARC_PROFILE_W = (.078, .073, .080, .081, .082, .070, .065, .073, .059, .047, .035, .035, .023)
