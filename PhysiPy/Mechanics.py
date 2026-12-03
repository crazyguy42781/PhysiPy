"""Mechanics formulas.

Plain numbers must use the SI unit named in each docstring (the one exception
is the angle in ``work``, which is in degrees). Quantities from a unit library
such as Pint or physipy can be passed instead; the result then carries units.
"""
import math


def velocity(initial_velocity, acceleration, time):
    """Return the final velocity under constant acceleration: v = u + at.

    Args:
        initial_velocity: Starting velocity (m/s).
        acceleration: Constant acceleration (m/s^2).
        time: Elapsed time (s).

    Returns:
        Final velocity (m/s).
    """
    return initial_velocity + acceleration * time


def displacement(initial_velocity, acceleration, time):
    """Return displacement under constant acceleration: s = ut + at^2 / 2.

    Args:
        initial_velocity: Starting velocity (m/s).
        acceleration: Constant acceleration (m/s^2).
        time: Elapsed time (s).

    Returns:
        Displacement (m).
    """
    return initial_velocity * time + 0.5 * acceleration * time ** 2


def acceleration(final_velocity, initial_velocity, time):
    """Return average acceleration: a = (v - u) / t.

    Args:
        final_velocity: Ending velocity (m/s).
        initial_velocity: Starting velocity (m/s).
        time: Elapsed time (s).

    Returns:
        Acceleration (m/s^2).
    """
    return (final_velocity - initial_velocity) / time


def uniform_accelerated_motion(initial_velocity, time, acceleration):
    """Return displacement and final velocity under constant acceleration.

    Args:
        initial_velocity: Starting velocity (m/s).
        time: Elapsed time (s).
        acceleration: Constant acceleration (m/s^2).

    Returns:
        A tuple of (displacement in m, final velocity in m/s).
    """
    return (displacement(initial_velocity, acceleration, time),
            velocity(initial_velocity, acceleration, time))


def force(mass, acceleration):
    """Return net force: F = ma.

    Args:
        mass: Mass (kg). This is not weight, which is a force.
        acceleration: Acceleration (m/s^2).

    Returns:
        Force (N).
    """
    return mass * acceleration


def work(force, displacement, angle=0):
    """Return work done by a constant force: W = F d cos(angle).

    Args:
        force: Force (N).
        displacement: Distance moved (m).
        angle: Angle between force and displacement. A plain number is in
            degrees. A unit-library angle may be in degrees or radians.

    Returns:
        Work (J).
    """
    # Unit-library angles convert themselves inside math.cos. Passing one
    # through math.radians would convert it twice and give a wrong answer.
    if not hasattr(angle, "to"):
        angle = math.radians(angle)
    return force * displacement * math.cos(angle)


def kinetic_energy(mass, velocity):
    """Return kinetic energy: KE = mv^2 / 2.

    Args:
        mass: Mass (kg).
        velocity: Speed (m/s).

    Returns:
        Kinetic energy (J).
    """
    return 0.5 * mass * velocity ** 2


def potential_energy(mass, height, gravitational_field_strength):
    """Return gravitational potential energy near a surface: PE = mgh.

    Args:
        mass: Mass (kg).
        height: Height above the reference level (m).
        gravitational_field_strength: Local g (N/kg, equal to m/s^2).
            About 9.81 on Earth.

    Returns:
        Potential energy (J).
    """
    return mass * height * gravitational_field_strength


def power(work, time):
    """Return average power: P = W / t.

    Args:
        work: Work done (J).
        time: Elapsed time (s).

    Returns:
        Power (W).
    """
    return work / time


def momentum(mass, velocity):
    """Return linear momentum: p = mv.

    Args:
        mass: Mass (kg).
        velocity: Velocity (m/s).

    Returns:
        Momentum (kg m/s).
    """
    return mass * velocity


def impulse(force, time):
    """Return the impulse of a constant force: J = Ft.

    Args:
        force: Force (N).
        time: Duration (s).

    Returns:
        Impulse (N s).
    """
    return force * time


def circular_velocity(radius, period):
    """Return speed in uniform circular motion: v = 2 pi r / T.

    Args:
        radius: Radius of the circle (m).
        period: Time for one revolution (s).

    Returns:
        Speed (m/s).
    """
    return 2 * math.pi * radius / period


def centripetal_acceleration(radius, velocity):
    """Return centripetal acceleration: a = v^2 / r.

    Args:
        radius: Radius of the circle (m).
        velocity: Speed along the circle (m/s).

    Returns:
        Acceleration toward the center (m/s^2).
    """
    return velocity ** 2 / radius


def torque(force, lever_arm):
    """Return torque from a force perpendicular to the lever arm.

    Args:
        force: Perpendicular force (N).
        lever_arm: Distance from the pivot (m).

    Returns:
        Torque (N m).
    """
    return force * lever_arm


def angular_velocity(angular_displacement, time):
    """Return average angular velocity.

    Args:
        angular_displacement: Angle turned (rad).
        time: Elapsed time (s).

    Returns:
        Angular velocity (rad/s).
    """
    return angular_displacement / time


def angular_acceleration(angular_velocity, time):
    """Return average angular acceleration, starting from rest.

    Args:
        angular_velocity: Final angular velocity (rad/s).
        time: Elapsed time (s).

    Returns:
        Angular acceleration (rad/s^2).
    """
    return angular_velocity / time