"""One CLI vocabulary for the serialized numerical settings contract."""

import argparse
from dataclasses import asdict

from .schema import Settings


def add_settings(parser):
    for key, value in asdict(Settings()).items():
        flag = "--" + key.replace("_", "-")
        if isinstance(value, bool):
            parser.add_argument(
                flag, action=argparse.BooleanOptionalAction, default=value
            )
        else:
            parser.add_argument(
                flag, type=type(value) if value is not None else str, default=value
            )


def settings_from_args(args):
    return Settings(**{key: getattr(args, key) for key in asdict(Settings())})
