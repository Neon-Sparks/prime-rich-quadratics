"""Lets the programs in software/ and panel/ find each other, and sets ROOT to this project folder
(the one that holds results/ and paper/)."""
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_at = 1
for _name in ("software", "panel"):
    _dir = os.path.join(ROOT, _name)
    if os.path.isdir(_dir) and _dir not in sys.path:
        sys.path.insert(_at, _dir)
        _at += 1
