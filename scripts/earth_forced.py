"""Full rigid approximation of the Müller motion history on the actual solver.

Plate rasters stay in their rotating material frames. Only boundary changes
move columns between frames. No later Earth heights or ocean ages are used.
"""
import argparse
import copy
import hashlib
import json
from pathlib import Path

import numpy as np

from planet_grid.fields import equirect_nodes, nearest_nodes, rotation
from planet_tectonics.graphops import fill_label_gaps
from scripts.earth_history import reduce_grid
from scripts.earth_replay import prescribe, restored, rotations
from scripts.plate_origins import erosion_peak, monitor
from scripts import earth_network, plate_checkpoint

COLUMNS = ('thick', 'sed', 'rock', 'cold', 'arc_load')
STATE = ('cont', 'born', 'orog', 'therm', 'slab', 'under')
DEFAULT_NETWORK_RULE = 'persist'
NETWORK_RULES = (DEFAULT_NETWORK_RULE, 'nearest')
CONTACT_RULES = ('raster', 'trench', 'transform', 'geometry', 'continuity', 'junction')


def load_stage(folder, age, g, *, incumbent=None):
    """Read nearest rigid labels, refining network motion when given departure hosts."""
    with np.load(folder/f'{age:03d}.npz') as d:
        ids, raw, omega = d['ids'], d['owner'], d['omega']
        net, v = d['network'], d['velocity']
        if (d['age'] != age or raw.shape != (g.size,) or not len(ids) or omega.shape != (len(ids), 3)
                or not np.isfinite(omega).all() or v.shape != (len(net), 3)
                or np.any((net < 0) | (net >= g.size)) or np.any(raw[net] >= 0)):
            raise ValueError('Invalid stage raster')
        missing = np.isin(raw, d['missing'])
    # Nearest rigid motion is also the fallback for missing and unreachable samples.
    source = np.where(missing, -1, raw).astype(np.int64)
    labels, _ = fill_label_gaps(source, g.nbr, g.dist)
    if np.any(labels < 0) or not np.array_equal(np.unique(labels), ids):
        raise ValueError('Incomplete rigid plate assignment')
    valid = np.isfinite(v).all(1)
    x = net[valid]
    if incumbent is not None:
        changed = earth_network.assign(g, labels, source >= 0, ids, omega, x, v[valid], incumbent)
    speed = np.cross(omega[np.searchsorted(ids, labels[x])], g.xyz[x])*g.radius/1e3
    a = g.area
    err = np.linalg.norm(speed-v[valid], axis=1)
    stats = dict(network_pct=100*a[net].sum()/a.sum(), missing_pct=100*a[missing].sum()/a.sum(),
                 approximate_pct=100*a[(raw < 0) | missing].sum()/a.sum(),
                 network_error_km_myr=np.average(err, weights=a[x]) if len(x) else None,
                 network_missing=len(net)-len(x))
    if incumbent is not None:
        stats.update(network_rule='persist', network_changed_km2=changed)
    return labels, dict(zip(ids.tolist(), omega, strict=True)), stats


def change_host(g, src, dst, donors, target, dst_world, *, complete_search=True, on_move=None):
    """Move material into vacant cells in the new host's frame.

    Pair a column only once. Prefer its nearest rotated site, then the
    closest immediate neighbour in the same territory. Occupied sites
    stay on the collision path. Volume follows the source cell area.
    complete_search=False reproduces the early exit of older histories.
    """
    if not len(donors):
        return 0.
    xyz = (g.xyz[donors]@src.Q.T)@dst.Q
    near = nearest_nodes(g, xyz)
    nbr = g.nbr[near]
    sites = np.column_stack((near, nbr))
    dist = np.sum((g.xyz[sites]-xyz[:, None])**2, axis=2)
    ok = (sites >= 0) & ~dst.mask[sites] & (target[dst_world[sites]] == dst.id)
    dist[~ok] = np.inf
    order = np.argsort(dist, axis=1)
    take = np.full(len(donors), -1)
    for col in order.T:
        rows = np.flatnonzero(take < 0)
        if not len(rows):
            break
        js = sites[rows, col[rows]]
        eligible = np.isfinite(dist[rows, col[rows]])
        valid = eligible & ~dst.mask[js]
        if not valid.any():
            # A winner at an earlier rank can have taken every site at
            # this rank. Only infinite distances rule out later choices.
            if complete_search and eligible.any():
                continue
            break
        rows, js = rows[valid], js[valid]
        first = np.argsort(dist[rows, col[rows]], kind='stable')
        _, pick = np.unique(js[first], return_index=True)
        use = first[pick]
        take[rows[use]] = js[use]
        dst.mask[js[use]] = True
    keep = take >= 0
    old, new = donors[keep], take[keep]
    if not len(old):
        return 0.
    if on_move is not None:
        on_move(src, old, dst, new)
    for key in STATE:
        getattr(dst, key)[new] = getattr(src, key)[old]
    for key in COLUMNS:
        getattr(dst, key)[new] = getattr(src, key)[old]*(g.area[old]/g.area[new])
    src.mask[old] = False
    src.cont[old] = False
    src.under[old] = 0
    src.slab[old] = 0
    return g.area[old].sum()


def _successor(sim, plate, labels):
    owned = sim.owner == plate.id
    if not owned.any():
        owned = sim._forward_nodes(plate)[plate.mask]
    ids, inv = np.unique(labels[owned], return_inverse=True)
    return int(ids[np.bincount(inv, weights=sim.g.area[owned]).argmax()])


def transfer(sim, hosts, labels, vectors):
    """Apply an external plate partition without reconstructing the material."""
    g = sim.g
    plates = {pl.id: pl for pl in sim.plates}
    separate = getattr(sim, 'separate_grids', False)
    # Key by internal grid ID. A reconstructed ID can disappear, return,
    # or be replaced again while a remnant of its original crust survives.
    remnants = {i: key for i, key in getattr(sim, 'remnants', {}).items() if i in plates}
    host = {k: pl for k, pl in hosts.items() if k in vectors and pl.id in plates}
    before = sim.continental_volume()
    prior_sed = sim.continental_sediment_volume()
    created = sorted(set(vectors)-host.keys())
    for k in created:
        sel = labels == k
        parent = np.bincount(sim.owner[sel], weights=g.area[sel]).argmax()
        child = sim._new_plate([0., 0., 1.], 0.)
        child.Q = plates[parent].Q.copy()
        host[k] = child
    # A new ID can inherit an entire retiring plate without regridding.
    # Otherwise weld into the main successor or retain a secondary grid.
    retired = []
    first_event = len(sim.events)
    for k, pl in hosts.items():
        if k in vectors or pl.id not in plates:
            continue
        into = _successor(sim, pl, labels)
        dst = host[into]
        # A retiring ocean grid can otherwise displace
        # the frame of a much larger continental donor at plate birth.
        policy = getattr(sim, 'parent_frame', None)
        empty = not dst.mask.any()
        preserve = (empty and policy in ('weld', 'retain') and not (pl.mask & pl.cont).any()
                    and not np.array_equal(pl.Q, dst.Q))
        # A reconstruction ID ending does not imply crustal shortening.
        # Move exposed columns one-to-one below. Unmatched continental
        # material keeps its own frame under the successor's rotation.
        keep_crust = getattr(sim, 'retain_continents', False) and (pl.mask & pl.cont).any()
        if empty and not preserve:
            sim.plates.remove(dst)
            host[into] = pl
        elif separate or keep_crust or (preserve and policy == 'retain'):
            remnants[pl.id] = into
        else:
            sim.merge(dst, pl)
        retired.append([int(k), into])
    track = separate or bool(remnants) or hasattr(sim, 'remnants')
    if track:
        successors = dict(retired)
        for i, key in remnants.items():
            if key not in vectors:
                remnants[i] = successors[key] if key in successors else _successor(sim, plates[i], labels)
    keys = np.array(sorted(host))
    target = np.array([host[k].id for k in keys])[np.searchsorted(keys, labels)]
    byid = {p.id: p for p in sim.plates}
    world = {p.id: sim._forward_nodes(p) for p in sim.plates}
    moves = []
    for src in sim.plates:
        live = np.flatnonzero(src.mask & (src.under == 0))
        w = world[src.id][live]
        diff = (sim.owner[w] == src.id) & (target[w] != src.id)
        live, pid = live[diff], target[w[diff]]
        for k in np.unique(pid):
            moves.append((src, byid[k], live[pid == k]))
    complete = getattr(sim, 'complete_host_search', True)
    on_move = getattr(sim, '_on_host_move', None)
    if getattr(sim, '_seam_reads', None):
        from planet_tectonics.contacts import transfer_reads
        observer = on_move

        def on_move(src, old, dst, new):
            transfer_reads(sim._seam_reads, src.id, old, dst.id, new)
            if observer is not None:
                observer(src, old, dst, new)
    moved = sum(change_host(g, src, dst, nodes, target, world[dst.id], complete_search=complete, on_move=on_move)
                for src, dst, nodes in moves)
    sim.plates = [pl for pl in sim.plates if pl.mask.any()]
    # A retained grid must try the primary destination above even if it
    # shares that rotation. Only the kinematic comparison groups them.
    if track:
        sim.remnants = {p.id: remnants[p.id] for p in sim.plates if p.id in remnants}
    # Evaluate kinematic agreement where each material cell is actually centred.
    unmatched = total = 0.
    for pl in sim.plates:
        ids = np.flatnonzero(pl.mask & (pl.under == 0))
        total += g.area[ids].sum()
        w = world[pl.id][ids]
        effective = pl.id
        if pl.id in remnants:
            if ids.size and getattr(sim, 'follow_material', False):
                # Most of the original territory may already have moved.
                # Minimize area on the wrong rotation for the surviving grid.
                keys, inv = np.unique(labels[w], return_inverse=True)
                sim.remnants[pl.id] = int(keys[np.bincount(inv, weights=g.area[ids]).argmax()])
            effective = host[sim.remnants[pl.id]].id
        unmatched += g.area[ids[target[w] != effective]].sum()
    v = sim.continental_volume()
    s = sim.continental_sediment_volume()
    stats = dict(created=created, retired=retired, transfer_km2=moved/1e6,
                 crust_delta_km3=(v-before)/1e9, sediment_delta_km3=(s-prior_sed)/1e9,
                 mismatch_pct=100*unmatched/total, reference_plates=len(vectors))
    if complete:
        stats['complete_host_search'] = True
    if getattr(sim, 'parent_frame', None):
        stats['parent_frame'] = sim.parent_frame
    if getattr(sim, 'retain_continents', False):
        stats['retain_continents'] = True
    if getattr(sim, 'conserve_refills', False):
        stats['conserve_refills'] = True
    if getattr(sim, 'carry_unread', True):
        stats['unread_carried'] = sum(e.get('unread_carried', 0) for e in sim.events[first_event:])
    if track:
        stats.update(remnant_grids=len(sim.remnants),
                     remnant_km2=sum(g.area[p.mask].sum() for p in sim.plates if p.id in sim.remnants)/1e6)
    return host, stats


def drive(sim, hosts, folder, age):
    rule = getattr(sim, 'network_rule', DEFAULT_NETWORK_RULE)
    if rule == 'persist':
        incumbent = earth_network.incumbents(sim, hosts)
        labels, vectors, stats = load_stage(folder, age, sim.g, incumbent=incumbent)
    elif rule == 'nearest':
        labels, vectors, stats = load_stage(folder, age, sim.g)
    else:
        raise ValueError('Unknown prescribed network rule')
    domains = getattr(sim, 'advect_domains', False)
    if domains and hasattr(sim, 'material_owner'):
        # Transfers and welds address material, not the previous kinematic partition.
        sim.owner = sim.material_owner
        del sim.material_owner
    host, moved = transfer(sim, hosts, labels, vectors)
    expected, rotations = {}, {}
    assigned = {p.id: k for k, p in host.items()}
    assigned.update(getattr(sim, 'remnants', {}))
    for pl in sim.plates:
        omega = vectors[assigned[pl.id]]
        angle = np.linalg.norm(omega)
        pl.speed = angle*sim.g.radius/1e4
        pl.axis = omega/angle if angle else np.array([0., 0., 1.])
        rotations[pl.id] = rotation(pl.axis, angle)
        expected[pl.id] = rotations[pl.id]@pl.Q
    if domains:
        # Prefer the primary grid, falling back to a surviving remnant if needed.
        primary = {key: pl.id for key, pl in host.items() if pl.id in rotations}
        for pl in sim.plates:
            primary.setdefault(assigned[pl.id], pl.id)
        keys = sorted(vectors)
        ids = np.array([primary.get(k, -1) for k in keys])
        departure = ids[np.searchsorted(keys, labels)]
        aliases = {pl.id: primary[assigned[pl.id]] for pl in sim.plates}
        sim._departure_domains = departure, rotations, aliases
        contact_rule = getattr(sim, 'contact_rule', 'raster')
        if contact_rule != 'raster':
            from scripts.earth_contacts import Contacts
            sim._contacts = Contacts(sim, age, primary, rotations, departure, aliases, contact_rule)
        if getattr(sim, 'crossing_rule', 'domain') != 'domain':
            sim._crossing_aliases = {i: k for i, k in aliases.items() if i != k}
            moved['crossing_rule'] = sim.crossing_rule
    try:
        sim.step()
        if sim.p.get('claim_rule') == 'local':
            moved.update(contact_rule='local', **sim.contact_stats)
    finally:
        if hasattr(sim, '_contacts'):
            moved.update(contact_rule=contact_rule, **sim._contacts.stats)
            del sim._contacts
    if domains:
        moved.update(advect_domains=True,
                     material_diff_pct=100*sim.g.area[sim.owner != sim.material_owner].sum()/sim.g.area.sum())
    if hasattr(sim, 'remnants'):
        sim.remnants = {p.id: sim.remnants[p.id] for p in sim.plates if p.id in sim.remnants}
    for pl in sim.plates:
        np.testing.assert_allclose(pl.Q, expected[pl.id], rtol=0, atol=1.e-8)
    return host, dict(**stats, **moved)


def checkpoint_ages(ages, years=250):
    """A checkpoint is a departure state for the resolved, changing-topology stages."""
    if len(set(ages)) != len(ages) or any(t < max(1, 250-years) or t > 240 for t in ages):
        raise ValueError('Choose distinct checkpoint ages from 240 Ma to the last simulated age (minimum 1 Ma)')
    return ages


def _identity(root):
    # Rebuilding the forcing requires the exact original initializers, including slab mode.
    digest = hashlib.sha256()
    names = ['initial.json', 'initial.npz', 'relief.npz']
    if json.loads((root/'initial.json').read_text()).get('inherited_slabs'):
        names.append('slabs.npz')
    for name in names:
        with (root/name).open('rb') as f:
            digest.update(hashlib.file_digest(f, 'sha256').digest())
    return 'earth-forced-v1-'+digest.hexdigest()


def _restore_driver(root):
    """Replay Earth Start's arm on the original, already inferred crust."""
    info = json.loads((root/'initial.json').read_text())
    changes = info.get('changes', {})
    if changes:
        from scripts.earth_start import parameters
        checked = parameters(','.join(f'{k}={v}' for k, v in changes.items()))
        if checked != changes:
            raise ValueError('Invalid Earth Start parameter overrides')
        changes = checked
    sim, meta = restored(root, changes or None, True)
    meta['changes'] = changes
    if 'params_effective' in info:
        # Tuples in the physical parameters are lists on disk.
        expected = json.loads(json.dumps(sim.p, allow_nan=False))
        if ('backarc_strip' not in info['params_effective'] and 'backarc_strip' not in changes
                and expected.get('backarc_strip') == 'any'):
            del expected['backarc_strip']
        if ('mantle_interface' not in info['params_effective'] and 'mantle_interface' not in changes
                and expected.get('mantle_interface') == 'open'):
            del expected['mantle_interface']
        if ('slab_transport' not in info['params_effective'] and 'slab_transport' not in changes
                and expected.get('slab_transport') == 'kinematic'):
            del expected['slab_transport']
        if info['params_effective'] != expected:
            raise ValueError('Effective parameters differ from Earth Start')
        meta['params_effective'] = info['params_effective']
    return sim, meta


def save_checkpoint(root, out, sim, hosts):
    age = int(-sim.t)
    checkpoint_ages([age])
    state = copy.copy(sim)
    state.network_rule = getattr(sim, 'network_rule', DEFAULT_NETWORK_RULE)
    state.complete_host_search = getattr(sim, 'complete_host_search', True)
    state.carry_unread = getattr(sim, 'carry_unread', True)
    state.host_keys = {key: plate.id for key, plate in hosts.items() if plate in sim.plates}
    plate_checkpoint._write(state, out/f'restart-{age:03}.npz', _identity(root))


def resume(root, age, folder='forced'):
    """Recover a prescribed departure state. Verify against the source run before branching."""
    checkpoint_ages([age])
    sim, meta = _restore_driver(root)
    prior = ()
    if 'params_effective' not in meta and 'lake_fill_rule' not in meta['changes']:
        # Before Earth Start saved effective parameters, prescribed checkpoints
        # recorded either no lake switch (linear) or the pass 192 exact rule.
        early = {k: v for k, v in sim.p.items() if k != 'lake_fill_rule'}
        prior = (early, dict(early, lake_fill_rule='exact'))
    if ('backarc_strip' not in meta.get('params_effective', meta['changes'])
            and sim.p.get('backarc_strip') == 'any'):
        # Match old snapshots exactly on every other setting. This
        # exception is local to unmodified pre-strip Earth histories.
        prior += tuple({k: v for k, v in p.items() if k != 'backarc_strip'} for p in (sim.p, *prior))
    if ('mantle_interface' not in meta.get('params_effective', meta['changes'])
            and sim.p.get('mantle_interface') == 'open'):
        prior += tuple({k: v for k, v in p.items() if k != 'mantle_interface'} for p in (sim.p, *prior))
    plate_checkpoint._read(root/folder/f'restart-{age:03}.npz', sim.g.n, sim.seed, sim.p['threads'],
                           _identity(root), sim, prior_params=prior)
    sim.p.setdefault('lake_fill_rule', 'linear')
    sim.p.setdefault('backarc_strip', 'any')
    sim.p.setdefault('mantle_interface', 'open')
    if sim.t != -age:
        raise ValueError('Checkpoint age differs')
    # Histories predating velocity-based assignment used nearest rigid motion.
    sim.network_rule = getattr(sim, 'network_rule', 'nearest')
    # Pre-pass-194 checkpoints stopped at the first rank with no winner.
    sim.complete_host_search = getattr(sim, 'complete_host_search', False)
    # Original histories could lose exposed material if a retiring plate
    # had no continental reader. Reproduce them on an old checkpoint only.
    sim.carry_unread = getattr(sim, 'carry_unread', False)
    by_id = {pl.id: pl for pl in sim.plates}
    hosts = {key: by_id[i] for key, i in sim.host_keys.items()}
    del sim.host_keys
    return sim, hosts


def verify(root, folder, age, until=0, *, observe=None, restart_folder=None):
    """Read-only verification of recorded fields and the per-step log, including host transitions."""
    from scripts.earth_drift import AGES
    from scripts.plate_origins import FIELDS
    out = root/folder
    if not 0 <= until < age:
        raise ValueError('Verify at least one step through a younger age')
    rows = [json.loads(line) for line in (out/'history.jsonl').read_text().splitlines()]
    if len(rows) <= 250-until:
        raise ValueError('Missing history through the requested age')
    sim, hosts = resume(root, age, folder if restart_folder is None else restart_folder)
    for t in range(age, until-1, -1):
        stats = {}
        if t < age:
            hosts, stats = drive(sim, hosts, root/'stages', t+1)
        state = sim.state()
        row = dict(**monitor(sim, state), sea=float(state['sea_level_m']), **stats)
        expected = rows[250-t]
        if t < age and row.get('network_rule', 'nearest') != expected.get('network_rule', 'nearest'):
            raise ValueError(f'Restart differs at {t} Ma on network rule')
        if t < age and row.get('complete_host_search', False) != expected.get('complete_host_search', False):
            raise ValueError(f'Restart differs at {t} Ma on host search')
        if t < age and ('unread_carried' in row) != ('unread_carried' in expected):
            raise ValueError(f'Restart differs at {t} Ma on unread continental material')
        if t < age and row.get('parent_frame') != expected.get('parent_frame'):
            raise ValueError(f'Restart differs at {t} Ma on parent frame')
        if t < age and row.get('retain_continents', False) != expected.get('retain_continents', False):
            raise ValueError(f'Restart differs at {t} Ma on continental retirement')
        if t < age and row.get('conserve_refills', False) != expected.get('conserve_refills', False):
            raise ValueError(f'Restart differs at {t} Ma on continental refills')
        if t < age and row.get('advect_domains', False) != expected.get('advect_domains', False):
            raise ValueError(f'Restart differs at {t} Ma on motion domains')
        if t < age and row.get('crossing_rule') != expected.get('crossing_rule'):
            raise ValueError(f'Restart differs at {t} Ma on crossing rule')
        if t < age and row.get('contact_rule', 'raster') != expected.get('contact_rule', 'raster'):
            raise ValueError(f'Restart differs at {t} Ma on contact rule')
        if 'before_erosion' in expected:
            row.update(erosion_peak(sim, state))
        for key, value in row.items():
            if value != expected[key]:
                raise ValueError(f'Restart differs at {t} Ma on {key}')
        if t in AGES:
            with np.load(out/f'{t:03}.npz') as saved:
                if ('material_plate_id' in state) != ('material_plate_id' in saved):
                    raise ValueError(f'Restart differs at {t} Ma on material field')
                keys = [*FIELDS, 'material_plate_id'] if 'material_plate_id' in state else FIELDS
                for key in keys:
                    np.testing.assert_array_equal(state[key], saved[key], err_msg=f'{t} Ma {key}')
        if observe is not None:
            observe(sim, hosts, state)
    print(f'Verified {age-until} prescribed steps from {age} through {until} Ma')


def resolve_crossing_rule(advect_domains, flow_power, requested):
    # Only a physical run with transported domains can use independent material crossings.
    independent = advect_domains and flow_power == 'physical'
    if requested is None:
        return 'material' if independent else 'domain'
    if requested == 'domain':
        return requested
    if requested not in ('material', 'burial', 'incoming') or not independent:
        raise ValueError('Material crossings require advected domains and physical slab supply')
    return requested


def resolve_domains(params, requested):
    if requested is not None:
        return requested
    return params['flow_power'] == 'physical' and params.get('mantle_interface') == 'partial'


def resolve_contacts(params, domains, standard_hosts, crossing_rule, contact_rule):
    """Use the same validation for the launcher and the prescribed driver."""
    # Pair the measured surface with incoming contacts on the standard
    # prescribed trajectory. Retain the historical comparison modes.
    if (crossing_rule is None and domains and resolve_domains(params, None) and standard_hosts
            and params.get('claim_rule', 'nearest') in ('nearest', 'footprint', 'local')):
        crossing_rule = 'incoming'
    if params.get('claim_rule') == 'local' and contact_rule != 'raster':
        raise ValueError('Choose either simulated or prescribed contacts')
    rule = resolve_crossing_rule(domains, params['flow_power'], crossing_rule)
    if contact_rule != 'raster' and (contact_rule not in CONTACT_RULES or rule != 'incoming' or not standard_hosts):
        raise ValueError('Contact geometry requires incoming crossings and standard host transfers')
    return rule


def configure_motion(sim, *, separate_grids=False, weld_continents=False, retain_parent_frame=False,
                     advect_domains=None, crossing_rule=None, contact_rule='raster'):
    """Set fresh-run policies only. Checkpoint restores keep their original rules."""
    advect_domains = resolve_domains(sim.p, advect_domains)
    rule = resolve_contacts(sim.p, advect_domains, not (separate_grids or weld_continents),
                            crossing_rule, contact_rule)
    if contact_rule != 'raster':
        sim.contact_rule = contact_rule
    if rule != 'domain':
        sim.crossing_rule = rule
    if advect_domains:
        sim.advect_domains = True
        if not (separate_grids or weld_continents):
            sim.retain_continents = True
            sim.conserve_refills = True
    if retain_parent_frame or advect_domains:
        sim.parent_frame = 'retain'
    if separate_grids:
        sim.separate_grids = True
        sim.follow_material = True


def run(root, folder, years=250, checkpoints=(), *, separate_grids=False, complete_host_search=True,
        retain_parent_frame=False, advect_domains=None, crossing_rule=None, network_rule=DEFAULT_NETWORK_RULE,
        weld_continents=False, contact_rule='raster'):
    from scripts.earth_drift import AGES
    from scripts.plate_origins import FIELDS
    if not 0 <= years <= 250 or not folder or Path(folder).name != folder or folder == '..':
        raise ValueError('Use 0 to 250 steps and a fresh subdirectory name')
    checkpoint_ages(checkpoints, years)
    if network_rule not in NETWORK_RULES:
        raise ValueError('Unknown prescribed network rule')
    sim, meta = _restore_driver(root)
    sim.network_rule = network_rule
    sim.complete_host_search = complete_host_search
    if crossing_rule is None and meta['changes'].get('claim_rule') == 'nearest':
        # An explicit shared parameter override requests the older coverage.
        crossing_rule = resolve_crossing_rule(resolve_domains(sim.p, advect_domains), sim.p['flow_power'], None)
    configure_motion(sim, separate_grids=separate_grids, weld_continents=weld_continents,
                     retain_parent_frame=retain_parent_frame, advect_domains=advect_domains,
                     crossing_rule=crossing_rule, contact_rule=contact_rule)
    out = root/folder
    out.mkdir(exist_ok=False)
    short = rotations(meta['initial_ids'])
    hosts = dict(zip(meta['initial_ids'], sim.plates, strict=True))
    idx = equirect_nodes(sim.g, 720)
    with (out/'history.jsonl').open('x') as log:
        for step in range(years+1):
            age = 250-step
            info = {}
            if 0 < step <= 10:
                expected = prescribe(sim, short[step-1])
                sim.step()
                np.testing.assert_allclose([pl.Q for pl in sim.plates], expected, rtol=0, atol=1.e-8)
            elif step > 10:
                hosts, info = drive(sim, hosts, root/'stages', age+1)
            st = sim.state()
            row = dict(**monitor(sim, st), sea=float(st['sea_level_m']), **info)
            if not step:
                row['network_rule'] = network_rule
                if meta['changes']:
                    row['changes'] = meta['changes']
                if 'params_effective' in meta:
                    row['params_effective'] = meta['params_effective']
            if step:
                row.update(erosion_peak(sim, st))
            print(json.dumps(row, allow_nan=False), file=log, flush=True)
            if age in AGES:
                fields = {k: st[k] for k in FIELDS}
                if 'material_plate_id' in st:
                    fields['material_plate_id'] = st['material_plate_id']
                np.savez_compressed(out/f'{age:03d}.npz', **fields, time_myr=-age)
            if step <= 10:
                np.save(out/f'prefix{step}.npy', reduce_grid(st['elevation_m'][idx], 4))
            if age in checkpoints:
                save_checkpoint(root, out, sim, hosts)
            print(age, row['plates'], round(row['peak']), round(row['volume_km3']/1e9, 3),
                  round(row.get('mismatch_pct', 0.), 2), flush=True)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('root', type=Path)
    parser.add_argument('--folder', default='forced')
    parser.add_argument('--years', type=int, default=250)
    parser.add_argument('--network-rule', choices=NETWORK_RULES,
                        help='Use persistent velocity assignment (default) or the original nearest rigid motion')
    retirement = parser.add_mutually_exclusive_group()
    retirement.add_argument('--weld-continents', action='store_true',
                            help='Reproduce the earlier forced welds on continental retirement')
    retirement.add_argument('--separate-grids', action='store_true',
                            help='Experimental. Retain unresolved crust on retiring grids and rotate by remaining area')
    parser.add_argument('--advect-domains', action=argparse.BooleanOptionalAction,
                        help='Transport motion domains independently (default for physical partial flow)')
    parser.add_argument('--crossing-rule', choices=('domain', 'material', 'burial', 'incoming'),
                        help='Incoming uses measured ocean area and checks beneath overriding continents')
    parser.add_argument('--contact-rule', choices=CONTACT_RULES,
                        help='Trench, transform, both (geometry), add ongoing burial (continuity), or also resolve ties (junction)')
    parser.add_argument('--retain-parent-frame', action='store_true',
                        help='Experimental. Keep the dominant donor grid when an ocean plate retires into a new ID')
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument('--checkpoints', nargs='+', type=int, default=[], metavar='MA')
    mode.add_argument('--verify-from', type=int, metavar='MA', help='Read-only replay from this age to 250 minus --years')
    args = parser.parse_args()
    if args.verify_from is not None:
        if (args.separate_grids or args.weld_continents or args.retain_parent_frame
                or args.advect_domains is not None or args.crossing_rule or args.network_rule or args.contact_rule):
            parser.error('Replay uses the policies stored in the checkpoint')
        verify(args.root, args.folder, args.verify_from, 250-args.years)
    else:
        run(args.root, args.folder, args.years, args.checkpoints, separate_grids=args.separate_grids,
            retain_parent_frame=args.retain_parent_frame, advect_domains=args.advect_domains,
            weld_continents=args.weld_continents, contact_rule=args.contact_rule or 'raster',
            crossing_rule=args.crossing_rule, network_rule=args.network_rule or DEFAULT_NETWORK_RULE)
