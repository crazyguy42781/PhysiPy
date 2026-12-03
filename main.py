from PhysiPy import Electricity, Gravitation

def main():
    print("ran")

    # Setting variables
    voltage = 230
    current = 10
    resistance = 20

    # Calling the function and printing the answer
    answer = Electricity.current(voltage, resistance)
    print(f"Electricity Current answer >> {answer}")
    answer = Electricity.resistance(25, 10)
    print(f'Electricity Resistace answer >> {answer:,}')

    mass = 25
    distance = 1200

    answer = Gravitation.gravitational_acceleration(mass, distance)
    print(f'Gravitation Gravitational Acceleration answer >> {answer}')


if __name__ == '__main__':
    main()