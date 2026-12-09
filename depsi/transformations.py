"""Geocoding module.

Functions for transformations between WGS84 coordinates (lat, lon, ellipsoid height) and
Radar Coordinates (azimuth, range, ellipsoid height), as well as back and forth between ECEF coordinates (X, Y, Z)
and time coordinates (time).

When transferring from Radar to WGS84, the following steps are performed (in radar_to_latlonh):
1. radar_to_xyz (calling radar_to_time internally)
2. xyz_to_latlonh

When transfering from WGS84 to Radar, the following steps are performed (in latlonh_to_radar or latlonh_to_radar_vec):
1. latlonh_to_xyz
2. xyz_to_time
3. time_to_radar
"""

import collections
import datetime
import logging
from typing import Literal

import numpy as np
import pyproj
from numpy.polynomial.chebyshev import chebval

logger = logging.getLogger(__name__)

SPEED_OF_LIGHT = 299792458.0
WGS84 = pyproj.CRS.from_epsg(4326).ellipsoid

OrbitFit = collections.namedtuple("OrbitFit", "time0, cx, cy, cz, cvx, cvy, cvz, cax, cay, caz")

VALIDATION_NONORBIT_KEYS = {
    "radar_to_latlonh": [
        "scene_centre_longitude",
        "scene_centre_latitude",
        "first_azimuth_time",
        "pulse_repetition_frequency",
        "first_range_time",
        "range_sampling_rate",
    ],
    "latlonh_to_radar": ["first_azimuth_time", "number_of_rows", "pulse_repetition_frequency"],
}


def seconds_of_day(t: np.datetime64) -> float:
    """Calculate the number of seconds elapsed since the start of the day for a given epoch.

    Parameters
    ----------
    t: np.datetime64
        Epoch to be converted

    Returns
    -------
    float
        Number of seconds elapsed since the start of that day
    """
    day_start = t.astype("datetime64[D]")
    total_seconds = (t - day_start).astype("timedelta64[ns]").astype(float) * 1e-9

    return total_seconds


def latlonh_to_xyz(latlonh: np.ndarray) -> np.ndarray:
    """Transform WGS84 coordinates to ECEF coordinates.

    Transformation of ellipsoidal to Cartesian geocentric (ECEF) coordinates using WGS84 ellipsoid.

    Parameters
    ----------
    latlonh: np.ndarray
        latitude, longitude, ellipsoidal height coordinates as a numpy array in [degrees/m] of shape (N, 3).

    Returns
    -------
    xyz: np.ndarray
        Cartesian geocentric coordinates in [m].
    """
    transformer = pyproj.Transformer.from_crs("EPSG:4979", "EPSG:4978", always_xy=True)
    x, y, z = transformer.transform(latlonh[:, 1], latlonh[:, 0], latlonh[:, 2])

    return np.column_stack((x, y, z))


def xyz_to_latlonh(xyz: np.ndarray) -> np.ndarray:
    """Transform ECEF Coordinates to WGS84 coordinates.

    Transformation of geocentric Cartesian (ECEF) coordinates to WGS84 ellipsoidal coordinates
    using iteration method.

    Parameters
    ----------
    xyz: np.ndarray
        x, y, z Cartesian geocentric coordinates in metres of shape (N, 3).

    Returns
    -------
    latlonh: np.ndarray
        Latitude, longitude, ellipsoidal height coordinates as degrees and metres.
    """
    transformer = pyproj.Transformer.from_crs("EPSG:4978", "EPSG:4979", always_xy=True)
    lon, lat, h = transformer.transform(xyz[:, 0], xyz[:, 1], xyz[:, 2])

    return np.column_stack((lat, lon, h))


def orbit_fit(orbit_time: np.ndarray, xyz_pos: np.ndarray, xyz_vel: np.ndarray | None) -> OrbitFit:
    """Fit orbit based on state vector using Chebyshev polynomials.

    Satellite state vector interpolation using Chebyshev polynomials of
    7th order. Function returns Chebyshev polynomial coefficients. Use
    these to evaluate orbit state at given time via function 'orbit_eval'.

    Parameters
    ----------
    orbit_time: np.ndarray
        Time vector of satellite state data extracted from image metadata
    xyz_pos: np.ndarray
        Position vector of satellite state data
    xyz_vel: np.ndarray | None
        Velocity vector of satellite state data. If `None`, it is estimated from `xyz_pos`

    Returns
    -------
    collections.namedtuple
        Returns OrbitFit instance with interpolated data.

    """
    # time argument px (centered around mid-interval)
    time0 = (min(orbit_time) + max(orbit_time)) / 2
    px = orbit_time - time0

    # fit position
    cx = np.polynomial.chebyshev.chebfit(px, xyz_pos[:, 0], 7)
    cy = np.polynomial.chebyshev.chebfit(px, xyz_pos[:, 1], 7)
    cz = np.polynomial.chebyshev.chebfit(px, xyz_pos[:, 2], 7)

    if xyz_vel is None:  # Doris does not return velocity state data --> we calculate it instead
        cvx = np.polynomial.chebyshev.chebder(cx)
        cvy = np.polynomial.chebyshev.chebder(cy)
        cvz = np.polynomial.chebyshev.chebder(cz)
    else:
        # fit velocity
        cvx = np.polynomial.chebyshev.chebfit(px, xyz_vel[:, 0], 7)
        cvy = np.polynomial.chebyshev.chebfit(px, xyz_vel[:, 1], 7)
        cvz = np.polynomial.chebyshev.chebfit(px, xyz_vel[:, 2], 7)

    # fit acceleration
    cax = np.polynomial.chebyshev.chebder(cvx)
    cay = np.polynomial.chebyshev.chebder(cvy)
    caz = np.polynomial.chebyshev.chebder(cvz)

    return OrbitFit(time0, cx, cy, cz, cvx, cvy, cvz, cax, cay, caz)


def orbit_eval(orbit: OrbitFit, azimuth_time: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """Evaluate the orbit state vector of `orbit_fit`.

    Evaluate orbit state vector (XYZ) at given azimuth time using fitted Chebyshev
    polynomials by function 'orbit_fit'.

    Parameters
    ----------
    orbit: collections.namedtuple
        Orbit fit instance generated by 'orbit_fit' function.
    azimuth_time: np.ndarray
        Azimuth time in seconds from start of the day.

    Returns
    -------
    tuple
        Satellite position and velocity arrays in geocentric Cartesian system (XYZ).

    """
    # evaluate position at requested azimuth epoch:
    x = chebval(azimuth_time - orbit.time0, orbit.cx)
    y = chebval(azimuth_time - orbit.time0, orbit.cy)
    z = chebval(azimuth_time - orbit.time0, orbit.cz)

    # velocity at epoch t
    vel_x = chebval(azimuth_time - orbit.time0, orbit.cvx)
    vel_y = chebval(azimuth_time - orbit.time0, orbit.cvy)
    vel_z = chebval(azimuth_time - orbit.time0, orbit.cvz)

    return np.column_stack((x, y, z)), np.column_stack((vel_x, vel_y, vel_z))


def xyz_to_topocentric(xyz: np.ndarray, sat_xyz: np.ndarray) -> np.ndarray:
    """Transform XYZ coordinates to topocentric coordinates (incidence, azimuth, distance).

    Calculate the topocentric coordinates (incidence, azimuth angle, distance) from
    the Cartesian coordinates (XYZ) of topocenter (target) to the satellite

    Parameters
    ----------
    xyz: np.ndarray
        x, y, z Cartesian geocentric coordinates of the topocenter in metres.
    sat_xyz: np.ndarray
        x, y, z Cartesian geocentric coordinates of the satellite in metres.

    Returns
    -------
    np.ndarray
        Array of incidence angle, azimuth angle (measured from north), in radians,
        and distance, measured in meteres

    """
    dx = sat_xyz - xyz
    latlonh = xyz_to_latlonh(xyz)
    latlonh = np.column_stack((np.deg2rad(latlonh[:, :2]), latlonh[:, 2]))

    if xyz.ndim < 2:
        dx = dx[None, :]
        latlonh = latlonh[None, :]

    normal = np.column_stack(
        (
            np.cos(latlonh[:, 0]) * np.cos(latlonh[:, 1]),
            np.cos(latlonh[:, 0]) * np.sin(latlonh[:, 1]),
            np.sin(latlonh[:, 0]),
        )
    )

    ip = np.sum(normal * dx, axis=1)
    distance = np.linalg.norm(dx, axis=1)
    incidence = np.arccos(ip / distance)
    azimuth_angle = np.arctan2(-normal[:, 1] * dx[:, 0] + normal[:, 0] * dx[:, 1], ip * -normal[:, 2] + dx[:, 2])
    return np.column_stack((incidence, azimuth_angle, distance))


def latlonh_to_radar(latlonh: np.ndarray, metadata: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Transform WGS84 coordinates to radar coordinates (azimuth, range).

    Transformation of ellipsoidal geodetic coordinates to radar coordinates
    (azimuth,range), without auxuliary corrections.

    Parameters
    ----------
    latlonh: np.ndarray
        Ellipsoidal geodetic coordinates (latitude, longitude, ellipsoidal height)
        in radians and meters.
    metadata: dict
        Image metadata, at least `orbit_time`, `orbit_position`, `orbit_velocity`, `first_azimuth_time`,
        `number_of_rows` and `pulse_repetition_frequency`

    Returns
    -------
    tuple
        Radar coordinates (azimuth, range).

    """
    metadata_validated = validate_geocoding_metadata(metadata, mode="latlonh_to_radar", orbit_required=True)

    xyz = latlonh_to_xyz(latlonh)

    # get time coords
    azimuth_time, range_time, satellite_vector = xyz_to_time(xyz, metadata_validated)

    # convert to pixels
    return time_to_radar(azimuth_time, range_time, metadata_validated)


def latlonh_to_radar_vec(latlonh: np.ndarray, metadata: dict) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Transform WGS84 coordinates to radar coordinates (azimuth, range) in vectorized format.

    Transformation of ellipsoidal geodetic coordinates to radar coordinates
    (azimuth,range), without auxuliary corrections.

    Parameters
    ----------
    latlonh: np.ndarray
        Ellipsoidal geodetic coordinates (latitude, longitude, ellipsoidal height)
        in radians and meters.
    metadata: dict
        Image metadata, at least `orbit_time`, `orbit_position`, `orbit_velocity`, `first_azimuth_time`,
        `number_of_rows` and `pulse_repetition_frequency`

    Returns
    -------
    tuple
        Radar coordinates (azimuth, range).

    """
    metadata_validated = validate_geocoding_metadata(metadata, mode="latlonh_to_radar", orbit_required=True)

    xyz = latlonh_to_xyz(latlonh)

    # get time coords
    azimuth_time, range_time, satellite_vector = xyz_to_time_vec(xyz, metadata_validated)

    # convert to pixels
    return time_to_radar(azimuth_time, range_time, metadata_validated)


def xyz_to_time(
    xyz: np.ndarray, metadata: dict, maxiter: int = 10, criter: float = 1e-10
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Transform ECEF coordinates to radar time coordinates (azimuth time, range time).

    Return azimuth time, range time and satellite vector for a target given in geocentric
    Cartesian coordinates (XYZ) by inverse range-Doppler solution.

    Parameters
    ----------
    xyz: np.ndarray
        ECEF coordinates (x, y, z) in meters, shape (N, 3).
    metadata: dict
        Image metadata, at least `orbit_time`, `orbit_position`, `orbit_velocity`, `first_azimuth_time`,
        `number_of_rows` and `pulse_repetition_frequency`
    maxiter: int, default 10
        How many iterations at most to perform in the optimization
    criter: float, default 1e-10
        The limit below which the solution is accepted as converged

    Returns
    -------
    tuple
        (azimuth time, range time (two-way), satellite vector (N, 3))

    """
    orbit = orbit_fit(
        metadata["orbit_time"],
        metadata["orbit_position"],
        metadata["orbit_velocity"],
    )

    # initial value for azimuth time:
    t0 = seconds_of_day(metadata["first_azimuth_time"])
    t0 += (np.round(metadata["azimuth0"] + metadata["number_of_rows"] / 2) - 1) / metadata["pulse_repetition_frequency"]

    xyz = np.asarray(xyz)
    if xyz.ndim == 1:
        xyz = xyz[None, :]

    if xyz.ndim != 2 or xyz.shape[1] != 3:
        raise ValueError(f"xyz must have shape (N, 3), got {xyz.shape}")

    # loop through points
    n_points = xyz.shape[0]
    t_azimuth = np.empty(n_points, dtype=datetime.datetime)
    t_range = np.empty(n_points)
    sat_xyz = np.empty((n_points, 3))

    for idx, coord in enumerate(xyz):
        i = 1
        while i < maxiter:
            dx = coord[0] - chebval(t0 - orbit.time0, orbit.cx)
            dy = coord[1] - chebval(t0 - orbit.time0, orbit.cy)
            dz = coord[2] - chebval(t0 - orbit.time0, orbit.cz)

            vx = chebval(t0 - orbit.time0, orbit.cvx)
            vy = chebval(t0 - orbit.time0, orbit.cvy)
            vz = chebval(t0 - orbit.time0, orbit.cvz)

            ax = chebval(t0 - orbit.time0, orbit.cax)
            ay = chebval(t0 - orbit.time0, orbit.cay)
            az = chebval(t0 - orbit.time0, orbit.caz)

            # inverse range-Doppler solution:
            dt = -(vx * dx + vy * dy + vz * dz) / (ax * dx + ay * dy + az * dz - vx**2 - vy**2 - vz**2)

            t0 = t0 + dt

            if np.abs(dt) < criter:
                break
            if i >= maxiter:
                logger.warning("Warning, range-Doppler solution didn't converge!")

            i += 1

        # compute corresponding range time and satellite position
        x_sat = chebval(t0 - orbit.time0, orbit.cx)
        y_sat = chebval(t0 - orbit.time0, orbit.cy)
        z_sat = chebval(t0 - orbit.time0, orbit.cz)
        sat_xyz[idx] = np.array([x_sat, y_sat, z_sat])

        t_range[idx] = (np.linalg.norm(coord - sat_xyz[idx]) / SPEED_OF_LIGHT) * 2  # 2-way!
        first_azimuth_time = metadata["first_azimuth_time"]
        first_azimuth_time = first_azimuth_time.astype("datetime64[us]").astype(datetime.datetime)
        t_azimuth[idx] = first_azimuth_time.replace(hour=0, minute=0, second=0, microsecond=0) + datetime.timedelta(
            seconds=t0
        )

    return t_azimuth, t_range, sat_xyz


def xyz_to_time_vec(
    xyz: np.ndarray, metadata: dict, maxiter: int = 10, criter: float = 1e-10
) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Transform ECEF coordinates to radar time coordinates (azimuth time, range time) in a vectorized manner.

    Return azimuth time, range time and satellite vector for a target given in geocentric
    Cartesian coordinates (XYZ) by inverse range-Doppler solution.

    Parameters
    ----------
    xyz: np.ndarray
        ECEF coordinates (x, y, z) in meters. Shape ( , 3) or (N, 3).
    metadata: dict
        Image metadata, at least `orbit_time`, `orbit_position`, `orbit_velocity`, `first_azimuth_time`,
        `number_of_rows` and `pulse_repetition_frequency`
    maxiter: int, default 10
        How many iterations at most to perform in the optimization
    criter: float, default 1e-10
        The limit below which the solution is accepted as converged

    Returns
    -------
    tuple
        (azimuth time, range time (two-way), satellite vector)

        - t_azimuth: 1D array of Python datetimes, shape (N,)
        - t_range:   1D float array, shape (N,)
        - sat_xyz:   ( , 3) for N=1, or (N, 3) for N>1
    """
    orbit = orbit_fit(
        metadata["orbit_time"],
        metadata["orbit_position"],
        metadata["orbit_velocity"],
    )

    t0 = seconds_of_day(metadata["first_azimuth_time"])
    t0 += (np.round(metadata["azimuth0"] + metadata["number_of_rows"] / 2) - 1) / metadata["pulse_repetition_frequency"]

    xyz = np.asarray(xyz)
    if xyz.ndim == 1:
        xyz = xyz[None, :]
    elif xyz.ndim != 2 or xyz.shape[1] != 3:
        raise ValueError("xyz must have shape ( , 3) or (N, 3)")

    N = xyz.shape[0]

    t = np.full(N, t0, dtype=float)

    # Newton iterations (vectorized over all points)
    for _ in range(maxiter):
        tau = t - orbit.time0

        # Satellite position, velocity, acceleration at each time
        x_sat = chebval(tau, orbit.cx)
        y_sat = chebval(tau, orbit.cy)
        z_sat = chebval(tau, orbit.cz)

        vx = chebval(tau, orbit.cvx)
        vy = chebval(tau, orbit.cvy)
        vz = chebval(tau, orbit.cvz)

        ax = chebval(tau, orbit.cax)
        ay = chebval(tau, orbit.cay)
        az = chebval(tau, orbit.caz)

        # Offsets target - satellite (shape (N,))
        dx = xyz[:, 0] - x_sat
        dy = xyz[:, 1] - y_sat
        dz = xyz[:, 2] - z_sat

        # Inverse range-Doppler solution (vectorized)
        num = -(vx * dx + vy * dy + vz * dz)
        den = ax * dx + ay * dy + az * dz - (vx**2 + vy**2 + vz**2)

        dt = num / den

        t = t + dt

        if np.max(np.abs(dt)) < criter:
            break
    else:
        logger.warning("Warning, range-Doppler solution didn't fully converge for all points!")

    # Final satellite positions for converged times
    tau = t - orbit.time0
    x_sat = chebval(tau, orbit.cx)
    y_sat = chebval(tau, orbit.cy)
    z_sat = chebval(tau, orbit.cz)

    sat_xyz = np.column_stack((x_sat, y_sat, z_sat))

    # Two-way range time
    diff = xyz - sat_xyz
    ranges = np.linalg.norm(diff, axis=1)
    t_range = 2.0 * ranges / SPEED_OF_LIGHT

    # Convert np.datetime64 to Python datetime
    first_azimuth_time = metadata["first_azimuth_time"]
    first_azimuth_time = first_azimuth_time.astype("datetime64[us]").astype(datetime.datetime)
    day_start = first_azimuth_time.replace(hour=0, minute=0, second=0, microsecond=0)

    # Azimuth times as a 1D array of Python datetime objects
    # day_start = metadata["first_azimuth_time"].replace(hour=0, minute=0, second=0, microsecond=0)
    t_azimuth = np.array(
        [day_start + datetime.timedelta(seconds=float(sec)) for sec in t],
        dtype=object,
    )

    return t_azimuth, t_range, sat_xyz


def time_to_radar(azimuth_time: datetime.datetime, range_time: float, metadata: dict) -> tuple[np.ndarray, np.ndarray]:
    """Convert Radar time representation to radar coordinates (azimuth, range).

    Return radar coordinates (azimuth,range) in pixels from time representation.

    Parameters
    ----------
    azimuth_time: datetime.datetime
        Azimuth time in UTC.
    range_time: float
        Range time in seconds, 2-way.
    metadata: dict
        Image metadata, at least `pulse_repetition_frequency`, `first_azimuth_time`, `range_sampling_rate`,
        `first_range_time`

    Returns
    -------
    tuple
        Radar coordinates (azimuth, range) in decimal pixels.

    """
    azimuth_coord = metadata["pulse_repetition_frequency"] * np.array(
        [(az - metadata["first_azimuth_time"]).total_seconds() for az in azimuth_time]
    )
    range_coord = metadata["range_sampling_rate"] * (range_time - metadata["first_range_time"])
    return azimuth_coord, range_coord


def radar_to_time(
    azimuth_coords: np.ndarray,
    range_coords: np.ndarray,
    metadata: dict,
) -> tuple[np.ndarray, np.ndarray]:
    """Convert radar coordinates (azimuth, range) to Radar time representation.

    Return time representation of radar coordinates from pixels (azimuth, range).

    Parameters
    ----------
    azimuth_coords: np.ndarray
        Azimuth pixel coordinates.
    range_coords: np.ndarray
        Range pixel coordinates.
    metadata: dict
        Image metadata, at least `pulse_repetition_frequency`, `first_azimuth_time`, `range_sampling_rate`,
        `first_range_time`

    Returns
    -------
    tuple
        Time radar coordinates, azimuth as datetime.datetime and range in 2-way seconds.

    """
    azimuth_time = metadata["first_azimuth_time"] + np.array(
        azimuth_coords / metadata["pulse_repetition_frequency"] * 1e9,
        dtype="timedelta64[ns]",
    )
    range_time = range_coords / metadata["range_sampling_rate"] + metadata["first_range_time"]
    return azimuth_time, range_time


def radar_to_xyz(
    azimuth_coords: np.ndarray,
    range_coords: np.ndarray,
    elevation: np.ndarray,
    metadata: dict,
    return_satellite_vector: bool = False,
) -> np.ndarray | tuple[np.ndarray, np.ndarray]:
    """Convert radar coordinates (azimuth, range) to ECEF XYZ Cartesian coordinates.

    Transformation from radar coordinates to geocentric Cartesian coordinates (XYZ).

    Parameters
    ----------
    azimuth_coords: np.ndarray
        Azimuth pixel radar coordinates.
    range_coords: np.ndarray
        Range pixel radar coordinates.
    elevation: np.ndarray
        Ellipsoidal elevation.
    metadata: dict
        Image metadata, at least `scene_centre_longitude`, `scene_centre_latitude`, `orbit_time`, `orbit_position`,
        `orbit_velocity`, `pulse_repetition_frequency`, `first_azimuth_time`, `range_sampling_rate`, `first_range_time`
    return_satellite_vector: bool, Optional
        Switch to return satellite state vector.

    Returns
    -------
    np.ndarray, tuple
        Return geocentric Cartesian coordinates (XYZ) as a single array or as a tuple
        with satellite state vector (Optional).

    """
    e2 = (WGS84.semi_major_metre**2 - WGS84.semi_minor_metre**2) / WGS84.semi_major_metre**2
    # iteration criterions:
    maxiter = 10
    criter = 1e-6

    # initialize iteration for scene center:
    center_lat = metadata["scene_centre_latitude"] / 180 * np.pi
    center_lon = metadata["scene_centre_longitude"] / 180 * np.pi
    center_N = WGS84.semi_major_metre / np.sqrt(1 - e2 * (np.sin(center_lat) ** 2))
    center_X = (center_N + np.mean(elevation)) * np.cos(center_lat) * np.cos(center_lon)
    center_Y = (center_N + np.mean(elevation)) * np.cos(center_lat) * np.sin(center_lon)
    center_Z = (center_N + np.mean(elevation) - e2 * center_N) * np.sin(center_lat)

    t_azimuth, t_range = radar_to_time(azimuth_coords, range_coords, metadata)
    orbit = orbit_fit(
        metadata["orbit_time"],
        metadata["orbit_position"],
        metadata["orbit_velocity"],
    )
    t_azimuth = np.array([seconds_of_day(t) for t in t_azimuth])
    sat_xyz, sat_vel = orbit_eval(orbit, t_azimuth)

    if sat_xyz.ndim < 2:
        sat_xyz = sat_xyz[None, :]
        sat_vel = sat_vel[None, :]

    xyz = np.empty(sat_xyz.shape)

    # loop through points:
    idx = 0
    for sat, vel, h, t in zip(sat_xyz, sat_vel, elevation, t_range, strict=False):
        x = center_X.copy()
        y = center_Y.copy()
        z = center_Z.copy()
        i = 1

        while i < maxiter:
            dx = x - sat[0]
            dy = y - sat[1]
            dz = z - sat[2]
            eq = -1 * np.array(
                [
                    vel[0] * dx + vel[1] * dy + vel[2] * dz,
                    dx**2 + dy**2 + dz**2 - (SPEED_OF_LIGHT * t / 2) ** 2,
                    (x**2 + y**2) / ((WGS84.semi_major_metre + h) ** 2) + (z / (WGS84.semi_minor_metre + h)) ** 2 - 1,
                ]
            )
            design = np.array(
                [
                    vel,
                    2 * np.array([dx, dy, dz]),
                    np.array(
                        [
                            2 * x / ((WGS84.semi_major_metre + h) ** 2),
                            2 * y / ((WGS84.semi_major_metre + h) ** 2),
                            2 * z / ((WGS84.semi_minor_metre + h) ** 2),
                        ]
                    ),
                ]
            )

            sol = np.linalg.solve(design, eq)
            x += sol[0]
            y += sol[1]
            z += sol[2]

            if np.any(np.abs(sol) > criter):
                if i < maxiter:
                    i += 1
                    continue
                else:
                    logger.warning(f"radar_to_xyz did not converge after {maxiter} iterations!")
            else:
                break
        xyz[idx] = np.array([x, y, z])
        idx += 1

    if return_satellite_vector:
        return xyz, sat_xyz

    return xyz


def radar_to_latlonh(
    azimuth_coords: np.ndarray,
    range_coords: np.ndarray,
    elevation: np.ndarray,
    metadata: dict,
) -> np.ndarray:
    """Convert radar coordinates (azimuth, range) to WGS84 Lat/lon/h coordinates.

    Parameters
    ----------
    azimuth_coords: np.ndarray
        Azimuth pixel radar coordinates.
    range_coords: np.ndarray
        Range pixel radar coordinates.
    elevation: np.ndarray
        Ellipsoidal elevation.
    metadata: dict
        Image metadata, at least `scene_centre_longitude`, `scene_centre_latitude`,
        `pulse_repetition_frequency`, `first_azimuth_time`, `range_sampling_rate`, `first_range_time`, and
        (`orbit_txyz` OR `orbit_time`, `orbit_position`), optionally `orbit_velocity`

    Returns
    -------
    np.ndarray, tuple
        Return latitude/longitude/height coordinates

    """
    metadata_validated = validate_geocoding_metadata(metadata, mode="radar_to_latlonh", orbit_required=True)
    xyz = radar_to_xyz(azimuth_coords, range_coords, elevation, metadata_validated, return_satellite_vector=False)
    latlonh = xyz_to_latlonh(xyz)
    return latlonh


def validate_geocoding_metadata(
    metadata: dict, mode: Literal["latlonh_to_radar", "radar_to_latlonh"], orbit_required: bool
) -> dict:
    """Validate that all fields necessary for the geocoding are present, and regulate the orbit metadata.

    Since DORIS v5 outputs `orbit_txyz` instead of orbit_time, orbit_position, and orbit_velocity, this function will
    assign the correct columns of `orbit_txyz` to the correct expected fields.

    Parameters
    ----------
    metadata: dict
        Metadata readout as per `sarxarray.read_metadata` (>=v1.2.2)
    mode: Literal["latlonh_to_radar", "radar_to_latlonh"]
        Which keys to check that exist
    orbit_required: bool
        Whether or not to construct `orbit_time`, `orbit_position` and `orbit_velocity` if they don't exist

    Returns
    -------
    dict
        The validated and corrected metadata dictionary

    """
    assert mode in VALIDATION_NONORBIT_KEYS.keys(), f"Unknown mode {mode}, known are {VALIDATION_NONORBIT_KEYS.keys()}"
    for key in VALIDATION_NONORBIT_KEYS[mode]:
        if key == "first_range_time":
            if metadata.get(key) is None:  # if first_range_time missing or None
                assert "first_range_time_burstwise" in metadata.keys(), (
                    "first_range_time is missing from metadata and cannot be reproduced from "
                    "first_range_time_burstwise, cannot proceed!"
                )
                metadata["first_range_time"] = min(np.array(metadata["first_range_time_burstwise"]).flatten())
        assert key in metadata.keys(), f"Key {key} is missing from metadata, cannot proceed!"

    if orbit_required:
        # Orbit info from DORIS5 is read in in orbit_txyz instead of orbit_time and orbit_position -->
        # needs to be split up
        if "orbit_time" not in metadata.keys():
            if "orbit_txyz" in metadata.keys():
                metadata["orbit_time"] = metadata["orbit_txyz"][:, 0]
            else:
                raise ValueError("Key orbit_time is missing and cannot be reconstructed from orbit_txyz!")

        if "orbit_position" not in metadata.keys():
            if "orbit_txyz" in metadata.keys():
                metadata["orbit_position"] = metadata["orbit_txyz"][:, 1:]
            else:
                raise ValueError("Key orbit_position is missing and cannot be reconstructed from orbit_txyz!")

        if "orbit_velocity" not in metadata.keys():
            metadata["orbit_velocity"] = None  # this one can be reconstructed when necessary

    return metadata


def angle(A: np.ndarray, B: np.ndarray) -> np.ndarray:
    """Calculate angles between corresponding vectors in A and B.

    Parameters
    ----------
    A, B : np.ndarray
        Arrays of shape (N, 3).

    Returns
    -------
    np.ndarray
        Angles in radians, shape (N,).
    """
    A = np.asarray(A)
    B = np.asarray(B)

    if A.shape != B.shape or A.ndim != 2 or A.shape[1] != 3:
        raise ValueError("A and B must have the same shape (N, 3).")

    dot = np.sum(A * B, axis=1)
    norm_A = np.linalg.norm(A, axis=1)
    norm_B = np.linalg.norm(B, axis=1)

    cos_angle = dot / (norm_A * norm_B)
    cos_angle = np.clip(cos_angle, -1.0, 1.0)  # not needed for our angles?

    return np.arccos(cos_angle)


def compute_h2ph(
    azimuth_coords: np.ndarray,
    range_coords: np.ndarray,
    elevation: np.ndarray,
    metadata_m: dict,
    metadata_d: dict,
) -> np.ndarray:
    """Compute Height-to-Phase (h2ph) factors.

    Parameters
    ----------
    azimuth_coords: np.ndarray
        Azimuth pixel radar coordinates.
    range_coords: np.ndarray
        Range pixel radar coordinates.
    elevation: np.ndarray
        Ellipsoidal elevation.
    metadata_m : dict
        Mother image metadata.
    metadata_d : dict
        Daughter image metadata.

    Returns
    -------
    np.ndarray, tuple
        Return h2ph factors

    """
    # h2ph = compute_ref_distance(azimuth_coords, range_coords, elevation + 0.5, metadata_m, metadata_d) -
    # compute_ref_distance(azimuth_coords, range_coords, elevation - 0.5, metadata_m, metadata_d)
    part1, _, _ = compute_ref_distance(azimuth_coords, range_coords, elevation + 0.5, metadata_m, metadata_d)

    part2, _, _ = compute_ref_distance(azimuth_coords, range_coords, elevation - 0.5, metadata_m, metadata_d)

    # h2ph = metadata_m_validated["wavelength"] / (-4 * np.pi) * (
    # compute_ref_phase(azimuth_coords, range_coords, elevation + 0.5, metadata_m, metadata_d) -
    # compute_ref_phase(azimuth_coords, range_coords, elevation - 0.5, metadata_m, metadata_d))

    # return h2ph
    return part1 - part2


def compute_ref_distance(
    azimuth_coords: np.ndarray,
    range_coords: np.ndarray,
    elevation: np.ndarray,
    metadata_m: dict,
    metadata_d: dict,
) -> np.ndarray:
    """Compute reference phase.

    Parameters
    ----------
    azimuth_coords: np.ndarray
        Azimuth pixel radar coordinates.
    range_coords: np.ndarray
        Range pixel radar coordinates.
    elevation: np.ndarray
        Ellipsoidal elevation.
    metadata_m : dict
        Mother image metadata.
    metadata_d : dict
        Daughter image metadata.

    Returns
    -------
    np.ndarray, tuple
        Return reference distance (1-way), incidence angle,
        and topocentric coordinates.

    """
    # Validate metadata
    metadata_m_validated = validate_geocoding_metadata(metadata_m, mode="radar_to_latlonh", orbit_required=True)
    metadata_d_validated = validate_geocoding_metadata(metadata_d, mode="radar_to_latlonh", orbit_required=True)

    # Get scatterer and mother satellite xyz positions
    xyz, sat_xyz = radar_to_xyz(
        azimuth_coords,
        range_coords,
        elevation,
        metadata_m_validated,
        return_satellite_vector=True,
    )

    # Mother satellite-to-target distance (one-way)
    distance_m = np.linalg.norm(sat_xyz - xyz, axis=1)

    # Mother range distance from radar timing
    distance_m2 = SPEED_OF_LIGHT * (
        metadata_m_validated["first_range_time"] / 2 + (range_coords / metadata_m_validated["range_sampling_rate"] / 2)
    )

    print(distance_m)
    print(distance_m2)
    print(xyz.shape)
    print(sat_xyz.shape)

    # Incidence and topocentric angles
    inc_angle = angle(xyz, sat_xyz - xyz)
    target_angles = xyz_to_topocentric(xyz, sat_xyz)

    # Get daughter satellite positions and range times
    # t_azimuth, t_range, sat_xyz_d = xyz_to_time_vec(
    #    xyz, metadata_d_validated
    # )
    t_azimuth, t_range, sat_xyz_d = xyz_to_time(xyz, metadata_d_validated)

    # Daughter satellite-to-target distance (one-way)
    distance_d = SPEED_OF_LIGHT * t_range / 2

    # return -4 * np.pi / metadata_m_validated["wavelength"] * (distance_m2 - distance_d)
    return distance_m2 - distance_d, inc_angle, target_angles


# reference_phase(
#           line,
#           pixel,
#           height,
#           self.__get_orbit_poly(None),
#           self.__get_orbit_poly(date),
#           self._distance_at_first_pixel(None),
#           self._distance_between_pixels(None),
#           *self._scene_center_latlon,
#           self._wavelength,
#           delta=delta,
#       )

# TODO:
# - implement xyz2zas
# - compare incidence angles
# - different: correct Doris h2ph with inc_angle ratio. Same as sg solution?
# - Find out how SNAP computes flat earth and topo
# - check SLC phase via interferometric phase examples
