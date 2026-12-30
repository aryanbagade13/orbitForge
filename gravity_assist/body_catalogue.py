"""Four-body transfer approximation; see docs/interplanetary_model.md.

GMs: https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/gm_de431.tpc
Planet mean radii: https://ssd.jpl.nasa.gov/planets/phys_par.html
Sun radius is the nominal 695700 km radius used by the existing project.
Jupiter/Saturn use system GMs with DE432s system barycentres, and approximate
planet radii for coarse safety screening. Earth uses Earth-centre GM.
"""

from .constants import G
from .models import CelestialBody


def transfer_bodies(body_names=("Sun", "Earth", "Jupiter", "Saturn")):
    # Each row contains: name, GM in km³/s², mean radius in km.
    parameters = [
        ("Sun", 1.3271244004193938e11, 695700.0),
        ("Mercury", 2.2031780000000021e4, 2439.4),
        ("Venus", 3.2485859200000006e5, 6051.8),
        ("Earth", 3.9860043543609598e5, 6371.0084),
        ("Mars", 4.2828375214000022e4, 3389.5),
        ("Jupiter", 1.2671276480000021e8, 69911.0),
        ("Saturn", 3.7940585200000003e7, 58232.0),
        ("Uranus", 5.7945486000000080e6, 25362.0),
        ("Neptune", 6.8365271005800236e6, 24622.0),
    ]

    # Map lowercase names to their parameter rows.
    catalogue = {
        name.lower(): (name, gm, radius)
        for name, gm, radius in parameters
    }

    bodies = []

    for body_name in body_names:
        key = body_name.strip().lower()

        if key not in catalogue:
            raise ValueError(f"Unknown body: {body_name}")

        name, gm, radius = catalogue[key]

        # Convert GM into the mass expected by CelestialBody.
        body = CelestialBody(name, gm / G, radius)
        bodies.append(body)

    return tuple(bodies)
