"""Construct post-departure states in the ephemeris's reference frame."""

import numpy as np

from .models import OrbitalState


def make_departure_state(ephemerides, body_name, relative_position_km,
                         relative_velocity_km_s):
    """Offsets use the same fixed axes as the ephemeris, not a rotating frame.

    Relative velocity is the actual velocity at this position, not v-infinity.
    This does not model launch, parking-orbit escape, or their propellant cost.
    """
    offset = OrbitalState(relative_position_km, relative_velocity_km_s)
    planet = ephemerides.get_state(body_name, 0.0)
    return OrbitalState(planet.position_km + offset.position_km,
                        planet.velocity_km_s + offset.velocity_km_s)


def escape_from_parking_orbit(provider, planet, v_inf_km_s, altitude_km):
    """Return the post-burn barycentric state and ideal circular escape burn.

    Choose a prograde escape plane containing the outgoing asymptote. The
    parking orbit is assumed to be freely oriented in that same plane.
    """
    if not np.isfinite(altitude_km) or altitude_km <= 0:
        raise ValueError("parking altitude must be positive and finite")
    excess = np.asarray(v_inf_km_s, dtype=float)
    speed = np.linalg.norm(excess)
    if excess.shape != (3,) or not np.isfinite(speed) or speed == 0:
        raise ValueError("v_inf_km_s must be a finite nonzero 3-vector")

    outgoing = excess / speed
    sideways = np.cross([0., 0., 1.], outgoing)
    if np.linalg.norm(sideways) < 1e-12:
        sideways = np.cross([1., 0., 0.], outgoing)
    sideways /= np.linalg.norm(sideways)

    # Rotate back from the outgoing asymptote by the true anomaly at infinity.
    radius = planet.radius_km + altitude_km
    eccentricity = 1.0 + radius * speed**2 / planet.mu
    cosine = -1.0 / eccentricity
    sine = np.sqrt(1.0 - cosine**2)
    radial = cosine * outgoing - sine * sideways
    tangent = sine * outgoing + cosine * sideways
    circular_speed = np.sqrt(planet.mu / radius)
    periapsis_speed = np.sqrt(speed**2 + 2.0 * planet.mu / radius)
    state = make_departure_state(
        provider, planet.name, radius * radial, periapsis_speed * tangent,
    )
    return state, float(periapsis_speed - circular_speed)
