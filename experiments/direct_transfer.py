"""Estimate a direct Earth transfer and optionally test a single course correction."""

import argparse
from datetime import date, datetime, timezone

import numpy as np

from gravity_assist.adaptive import simulate_adaptive_mission
from gravity_assist.body_catalogue import transfer_bodies
from gravity_assist.departure import escape_from_parking_orbit
from gravity_assist.ephemerides import JplEphemerisProvider, TabulatedEphemerisProvider
from gravity_assist.evaluation import assess_candidate
from gravity_assist.interplanetary import UnsafeTrajectoryError
from gravity_assist.manoeuvres import ImpulsiveManoeuvre
from gravity_assist.mission_candidate import MissionCandidate
from gravity_assist.mission_definition import MissionDefinition
from gravity_assist.transfer import direct_transfer, valid_destination


def make_flight(provider, transfer, initial_state, encounter_distance_km):
    """Prepare the multi-body model starting just after injection."""
    bodies = transfer_bodies(sorted(provider.supported_bodies))
    duration = transfer.flight_time_s
    definition = MissionDefinition(
        departure_epoch=provider.departure_epoch,
        reference_frame=provider.frame,
        initial_spacecraft_state=initial_state,
        flyby_body_names=(),
        destination_body_name=transfer.destination.name,
        arrival_time_bounds_s=(duration, duration),
        destination_max_distance_km=encounter_distance_km,
        minimum_altitudes_km={},
    )
    table = TabulatedEphemerisProvider(provider, [body.name for body in bodies], duration)
    return definition, table, bodies


def target_encounter(definition, table, bodies, baseline, burn_time_s):
    """Refine one burn at a fixed time, then evaluate it with the usual settings."""
    duration = baseline.times_s[-1]
    if not 0 < burn_time_s < duration:
        raise ValueError("correction time must be between departure and arrival")
    target = table.get_state(definition.destination_body_name, duration)
    offset = baseline.spacecraft_states[-1, :3] - target.position_km
    limit = definition.destination_max_distance_km
    if np.linalg.norm(offset) <= limit:
        raise ValueError("uncorrected flight is already within the encounter limit")
    # Aim partway inside the encounter limit on the same side of the planet.
    aim = 0.5 * limit * offset / np.linalg.norm(offset)

    def candidate(delta_v):
        return MissionCandidate((ImpulsiveManoeuvre(burn_time_s, delta_v),), duration)

    def arrival_offset(delta_v):
        trial = simulate_adaptive_mission(
            definition, candidate(delta_v), table, bodies, max_step_s=5 * 86400,
        )
        return trial.spacecraft_states[-1, :3] - target.position_km

    # Approximate the local change in arrival position per km/s along each axis.
    step = 1e-5  # km/s
    delta_v = np.zeros(3)
    offset = arrival_offset(delta_v)
    for _ in range(4):
        sensitivity = np.column_stack([
            (arrival_offset(delta_v + change) - offset) / step
            for change in step * np.eye(3)
        ])
        delta_v += np.linalg.solve(sensitivity, aim - offset)
        offset = arrival_offset(delta_v)
        if np.linalg.norm(offset) <= limit:
            break
    return assess_candidate(definition, candidate(delta_v), table, bodies)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--destination", type=valid_destination, default="Saturn")
    parser.add_argument("--departure", type=date.fromisoformat, default="2031-08-13",
                        help="YYYY-MM-DD at midnight UTC")
    parser.add_argument("--days", type=float, default=2192)
    parser.add_argument("--parking-altitude-km", type=float, default=300)
    parser.add_argument("--capture", nargs=2, type=float, metavar=("PERIAPSIS_KM", "APOAPSIS_KM"),
                        help="also estimate insertion using planet-centred radii")
    parser.add_argument("--propagate", action="store_true",
                        help="check the departure with the Sun and all eight planets")
    parser.add_argument("--correction-day", type=float,
                        help="also try a single burn on this flight day (implies --propagate)")
    args = parser.parse_args()
    if args.correction_day is not None and not 0 < args.correction_day < args.days:
        parser.error("correction day must be between departure and arrival")
    epoch = datetime.combine(args.departure, datetime.min.time(), tzinfo=timezone.utc)
    provider = JplEphemerisProvider(epoch)
    try:
        transfer = direct_transfer(provider, args.destination, args.days * 86400)
        earth, = transfer_bodies(("Earth",))
        initial, escape_burn = escape_from_parking_orbit(
            provider, earth, transfer.departure_v_inf_km_s, args.parking_altitude_km,
        )
        if args.capture:
            capture_burn = transfer.arrival_burn_km_s(
                "orbit_insertion", periapsis_km=args.capture[0], apoapsis_km=args.capture[1],
            )
    except ValueError as exc:
        parser.error(str(exc))

    print(f"Earth to {transfer.destination.name} | {args.departure} UTC | {args.days:g} days")
    print(f"Lambert departure excess speed   {np.linalg.norm(transfer.departure_v_inf_km_s):.3f} km/s")
    print(f"Earth C3                         {transfer.c3_km2_s2:.3f} km²/s²")
    print(f"Escape burn from {args.parking_altitude_km:g} km altitude   {escape_burn:.3f} km/s")
    print(f"Lambert arrival excess speed     {np.linalg.norm(transfer.arrival_v_inf_km_s):.3f} km/s")
    print(f"Flyby arrival burn               {transfer.arrival_burn_km_s('flyby'):.3f} km/s")
    if args.capture:
        print(f"Ideal insertion burn             {capture_burn:.3f} km/s")

    if args.propagate or args.correction_day is not None:
        limit = 1_000_000.0
        print("\nChecking uncorrected flight with Sun and eight planets...", flush=True)
        definition, table, bodies = make_flight(provider, transfer, initial, limit)
        candidate = MissionCandidate((), transfer.flight_time_s)
        assessment = assess_candidate(definition, candidate, table, bodies)
        if assessment.evaluation is None:
            print(f"Flight stopped: {assessment.failure_reason}")
            return
        print(f"Distance at planned arrival      {assessment.evaluation.arrival_distance_km:,.0f} km")
        print(f"Within {limit:,.0f} km at arrival and clear of bodies: {assessment.evaluation.feasible}")
        if args.correction_day is None or assessment.evaluation.arrival_distance_km <= limit:
            return
        print(f"Trying a single burn on day {args.correction_day:g}...", flush=True)
        try:
            corrected = target_encounter(
                definition, table, bodies, assessment.result, args.correction_day * 86400,
            )
        except (UnsafeTrajectoryError, np.linalg.LinAlgError) as exc:
            print(f"Correction search stopped: {exc}")
            return
        if corrected.evaluation is None:
            print(f"Corrected flight stopped: {corrected.failure_reason}")
            return
        print(f"Correction magnitude             {1000 * corrected.total_delta_v_km_s:.2f} m/s")
        print(f"Corrected distance at arrival    {corrected.evaluation.arrival_distance_km:,.0f} km")
        closest = next(c for c in corrected.evaluation.closest_approaches
                       if c.body_name == transfer.destination.name)
        print(f"Closest approach through arrival {closest.distance_km:,.0f} km")
        print(f"Encounter test passed: {corrected.evaluation.feasible} (no capture burn simulated)")


if __name__ == "__main__":
    main()
