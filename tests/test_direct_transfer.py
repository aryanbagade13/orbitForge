from datetime import datetime, timezone

import numpy as np
import pytest

from experiments.direct_transfer import target_encounter
from gravity_assist.adaptive import simulate_adaptive_mission
from gravity_assist.body_catalogue import transfer_bodies
from gravity_assist.departure import escape_from_parking_orbit
from gravity_assist.mission_candidate import MissionCandidate
from gravity_assist.mission_definition import MissionDefinition
from gravity_assist.models import CelestialBody, OrbitalState
from gravity_assist.transfer import direct_transfer


@pytest.fixture
def quarter_orbit():
    """Known circular arc, with different solar offsets at each endpoint."""
    sun, = transfer_bodies(("Sun",))
    radius = 1.5e8
    speed = np.sqrt(sun.mu / radius)
    duration = np.pi * radius / (2 * speed)
    states = {
        ("sun", 0): OrbitalState([1e5, 2e5, 0], [1, 2, 0]),
        ("earth", 0): OrbitalState([radius + 1e5, 2e5, 0], [4, speed + 2, 0]),
        ("sun", duration): OrbitalState([3e5, 4e5, 0], [3, 4, 0]),
        ("mars", duration): OrbitalState([3e5, radius + 4e5, 0], [3 - speed, 8, 0]),
    }

    class Provider:
        def get_state(self, name, time_s):
            return states[name.lower(), time_s]

    return direct_transfer(Provider(), " MArS ", duration)


def test_transfer_accounts_for_solar_motion_and_planet_velocities(quarter_orbit):
    transfer = quarter_orbit
    np.testing.assert_allclose(transfer.departure_v_inf_km_s, [-3, 0, 0], atol=1e-10)
    np.testing.assert_allclose(transfer.arrival_v_inf_km_s, [0, -4, 0], atol=1e-10)
    assert transfer.c3_km2_s2 == pytest.approx(9)
    assert transfer.arrival_burn_km_s("flyby") == 0
    mu = transfer.destination.mu
    circular_burn = np.sqrt(16 + 2 * mu / 4000) - np.sqrt(mu / 4000)
    assert transfer.arrival_burn_km_s(
        "orbit_insertion", periapsis_km=4000, apoapsis_km=4000,
    ) == pytest.approx(circular_burn)


@pytest.mark.parametrize("rp, ra", [(3000, 4000), (4000, None), (5000, 4000), (4000, np.inf)])
def test_invalid_capture_orbit(quarter_orbit, rp, ra):
    with pytest.raises(ValueError):
        quarter_orbit.arrival_burn_km_s("orbit_insertion", periapsis_km=rp, apoapsis_km=ra)


def test_parking_orbit_escape_has_requested_outgoing_asymptote():
    earth, = transfer_bodies(("Earth",))
    planet = OrbitalState([1e8, 2e8, 3e7], [-12, 24, 6])

    class Provider:
        def get_state(self, name, time_s):
            assert name == "Earth" and time_s == 0
            return planet

    excess = np.array([6., -4., 3.])
    state, burn = escape_from_parking_orbit(Provider(), earth, excess, 300)
    r = state.position_km - planet.position_km
    v = state.velocity_km_s - planet.velocity_km_s
    radius = np.linalg.norm(r)
    assert radius == pytest.approx(earth.radius_km + 300)
    assert np.dot(r, v) == pytest.approx(0, abs=1e-6)
    assert np.dot(v, v) - 2 * earth.mu / radius == pytest.approx(np.dot(excess, excess))
    assert burn == pytest.approx(np.linalg.norm(v) - np.sqrt(earth.mu / radius))
    # The eccentricity vector of the hyperbola fixes its outgoing direction.
    h = np.cross(r, v)
    e = np.cross(v, h) / earth.mu - r / radius
    outgoing = excess / np.linalg.norm(excess)
    assert np.dot(e, outgoing) == pytest.approx(-1)
    assert np.dot(np.cross(e, outgoing), h) > 0
    assert np.dot(h, outgoing) == pytest.approx(0, abs=1e-6)


def test_one_correction_reaches_a_moving_target_without_hitting_it():
    # Negligible gravity makes the expected burn easy to predict independently.
    class Provider:
        departure_epoch = datetime(2000, 1, 1, tzinfo=timezone.utc)
        frame = "test"

        def get_state(self, name, t):
            if name.lower() == "sun":
                return OrbitalState([0, -1000, 0], [0, 0, 0])
            return OrbitalState([100, 10 + 0.1 * t, 0], [0, 0.1, 0])

    bodies = (CelestialBody("Sun", 1, 1), CelestialBody("Mars", 1, 1))
    provider = Provider()
    definition = MissionDefinition(
        departure_epoch=provider.departure_epoch, reference_frame=provider.frame,
        initial_spacecraft_state=OrbitalState([0, 0, 0], [1, 0, 0]),
        flyby_body_names=(), destination_body_name="Mars",
        arrival_time_bounds_s=(100, 100), destination_max_distance_km=10,
        minimum_altitudes_km={},
    )
    baseline = simulate_adaptive_mission(definition, MissionCandidate((), 100), provider, bodies)
    corrected = target_encounter(definition, provider, bodies, baseline, 25)
    assert corrected.status == "feasible"
    assert corrected.evaluation.arrival_distance_km == pytest.approx(5)
    # Shift the arrival by 15 km over the remaining 75 seconds.
    assert corrected.total_delta_v_km_s == pytest.approx(0.2)
    assert len(corrected.result.manoeuvres) == 1
