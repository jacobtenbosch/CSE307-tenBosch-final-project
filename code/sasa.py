"""FreeSASA Lee-Richards calculation of component, complex and interface areas."""
import freesasa

PROBE_RADIUS_A = 1.4
DEFAULT_N_SLICES = 100

freesasa.setVerbosity(freesasa.nowarnings)


def _calc(atoms, n_slices):
    """Total and per-atom ASA for a list of structure_prep.Atom using their .radius."""
    s = freesasa.Structure()
    for a in atoms:
        s.addAtom(a.name.ljust(4) if len(a.name) < 4 else a.name, a.resname,
                  a.resid or "0", a.chain, a.x, a.y, a.z)
    if s.nAtoms() != len(atoms):
        raise RuntimeError(f"FreeSASA kept {s.nAtoms()} of {len(atoms)} atoms")
    for i, a in enumerate(atoms):
        s.setRadius(i, a.radius)
    params = freesasa.Parameters({
        "algorithm": freesasa.LeeRichards,
        "probe-radius": PROBE_RADIUS_A,
        "n-slices": n_slices,
    })
    res = freesasa.calc(s, params)
    return res.totalArea(), [res.atomArea(i) for i in range(len(atoms))]


def interface_areas(prepared, n_slices=DEFAULT_N_SLICES):
    """Three ASAs from the same coordinates; fills Atom.area_alone/area_complex."""
    c1 = prepared.atoms[:prepared.n1]
    c2 = prepared.atoms[prepared.n1:]
    asa1, per1 = _calc(c1, n_slices)
    asa2, per2 = _calc(c2, n_slices)
    asa_c, per_c = _calc(prepared.atoms, n_slices)
    for a, v in zip(c1 + c2, per1 + per2):
        a.area_alone = v
    for a, v in zip(prepared.atoms, per_c):
        a.area_complex = v
    lost1 = asa1 - sum(per_c[:prepared.n1])
    lost2 = asa2 - sum(per_c[prepared.n1:])
    return {
        "asa_component_1": asa1,
        "asa_component_2": asa2,
        "asa_complex": asa_c,
        "B": asa1 + asa2 - asa_c,
        "B_component_1": lost1,
        "B_component_2": lost2,
    }
