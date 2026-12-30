"""Two-body Lambert transfers using lamberthub's Izzo solver."""

import numpy as np
from lamberthub import izzo2015


def solve_transfer(mu, departure_position, arrival_position, flight_time_s):
    """Return departure and arrival velocity vectors in km/s.

    Positions are central-body-relative vectors in km, using the same axes.
    mu is in km^3/s^2; flight time is in seconds. Selects zero additional
    revolutions and positive-z angular momentum in the supplied frame.
    Collinear endpoints are unsupported. This does not include capture burns.
    """
    if not np.isfinite(mu) or mu <= 0:
        raise ValueError("mu must be positive and finite")
    if not np.isfinite(flight_time_s) or flight_time_s <= 0:
        raise ValueError("flight_time_s must be positive and finite")

    r1 = np.asarray(departure_position, dtype=float)
    r2 = np.asarray(arrival_position, dtype=float)
    for position in (r1, r2):
        if position.shape != (3,) or not np.all(np.isfinite(position)):
            raise ValueError("Positions must contain three finite numbers")
        if np.linalg.norm(position) == 0:
            raise ValueError("Positions cannot be at the central body's centre")

    if np.linalg.norm(np.cross(r1, r2)) == 0:
        raise ValueError("This wrapper does not support collinear endpoints")

    departure_velocity, arrival_velocity = izzo2015(
        float(mu), r1, r2, float(flight_time_s), M=0, prograde=True,
    )
    if not np.all(np.isfinite([departure_velocity, arrival_velocity])):
        raise RuntimeError("Lambert solver returned non-finite velocities")
    return departure_velocity, arrival_velocity
