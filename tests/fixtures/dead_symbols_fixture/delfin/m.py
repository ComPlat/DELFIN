def dead_one():
    return 1

def used_in_own_file():
    return dead_one() + 1

def exported():
    return 3

def f(x):
    return x

__all__ = ["exported"]
