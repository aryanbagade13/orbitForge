"""Sun-relative direct transfers from Earth."""

from dataclasses import dataclass
from numbers import Real

import numpy as np

from .arrival import arrival_delta_v
from .body_catalogue import transfer_bodies
from .lambert import solve_transfer
from .models import CelestialBody, OrbitalState


def heliocentric_state(provider, body_name, time_s):
    body = provider.get_state(body_name, time_s)
    sun = provider.get_state("Sun", time_s)

    position_km = body.position_km - sun.position_km
    velocity_km_s = body.velocity_km_s - sun.velocity_km_s

    return position_km, velocity_km_s


def transfer_endpoints(provider, departure_body, arrival_body, flight_time_s):
    """Return Sun-relative planet states at departure and arrival.

    Positions are in km; velocities are in km/s.
    """
    if isinstance(flight_time_s, (bool, np.bool_)) or not isinstance(flight_time_s, Real):
        raise TypeError("flight_time_s must be a real number")
    if not np.isfinite(flight_time_s) or flight_time_s <= 0:
        raise ValueError("flight_time_s must be positive and finite")

    departure_position, departure_velocity = heliocentric_state(
        provider, departure_body, 0.0
    )
    arrival_position, arrival_velocity = heliocentric_state(
        provider, arrival_body, flight_time_s
    )

    return (
        departure_position,
        departure_velocity,
        arrival_position,
        arrival_velocity,
    )


def relative_speed(spacecraft_velocity_km_s: np.ndarray, planet_velocity_km_s: np.ndarray):
    v_rel = planet_velocity_km_s - spacecraft_velocity_km_s
    magnitude_v_rel = np.linalg.norm(v_rel)
    return magnitude_v_rel


def hohmann_transfer_time(mu, departure_radius_km, arrival_radius_km):
    """Returns the half-ellipse transfer time between circular, coplanar orbits.

    mu is the central body's gravitational parameter in km^3/s^2.
    Both orbital radii are in km; the returned duration is in seconds.
    """
    if mu <= 0 or departure_radius_km <= 0 or arrival_radius_km <= 0:
        raise ValueError("mu and both orbital radii must be positive")

    semi_major_axis = (departure_radius_km + arrival_radius_km) / 2
    return np.pi * np.sqrt(semi_major_axis**3 / mu)


def valid_destination(body_name: str):
    valid_body_names = {"mercury", "venus", "mars", "jupiter", "saturn", "uranus", "neptune"}
    body_name = body_name.lower().strip()
    if body_name not in valid_body_names:
        raise ValueError(f"Invalid body name: {body_name}")
    return body_name


def prepare_transfer(provider, destination, flight_time_s):
    destination = valid_destination(destination)

    bodies = transfer_bodies(("Sun", "Earth", destination))

    endpoints = transfer_endpoints(
        provider,
        "Earth",
        destination,
        flight_time_s,
    )

    return {
        "destination": destination,
        "flight_time_s": flight_time_s,
        "bodies": bodies,
        "endpoints": endpoints,
    }


@dataclass(frozen=True)
class DirectTransfer:
    """Sun-relative spacecraft states and planet-relative excess velocities."""

    destination: CelestialBody
    flight_time_s: float
    departure: OrbitalState
    arrival: OrbitalState
    departure_v_inf_km_s: np.ndarray
    arrival_v_inf_km_s: np.ndarray

    @property
    def c3_km2_s2(self):
        return float(np.dot(self.departure_v_inf_km_s, self.departure_v_inf_km_s))

    def arrival_burn_km_s(self, mode, *, periapsis_km=None, apoapsis_km=None):
        """Estimate the arrival burn using radii measured from the planet centre."""
        if mode == "orbit_insertion":
            if periapsis_km is None or apoapsis_km is None:
                raise ValueError("orbit insertion requires both periapsis and apoapsis")
            if not np.isfinite([periapsis_km, apoapsis_km]).all():
                raise ValueError("orbit radii must be finite")
            if periapsis_km <= self.destination.radius_km:
                raise ValueError("periapsis must be above the planet's mean radius")
        return arrival_delta_v(
            mode, self.destination.mu, periapsis_km, apoapsis_km,
            np.linalg.norm(self.arrival_v_inf_km_s),
        )


def direct_transfer(provider, destination, flight_time_s) -> DirectTransfer:
    """Solve the prograde, zero-revolution Sun-only arc from the provider epoch."""
    transfer = prepare_transfer(provider, destination, flight_time_s)
    sun, _, target = transfer["bodies"]
    r1, earth_velocity, r2, target_velocity = transfer["endpoints"]
    v1, v2 = solve_transfer(sun.mu, r1, r2, flight_time_s)
    return DirectTransfer(
        destination=target,
        flight_time_s=flight_time_s,
        departure=OrbitalState(r1, v1),
        arrival=OrbitalState(r2, v2),
        departure_v_inf_km_s=v1 - earth_velocity,
        arrival_v_inf_km_s=v2 - target_velocity,
    )
