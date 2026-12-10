"""ctypes wrapper of the fstengine C++ engine (medicc/fstengine/src).

Each Model owns one engine handle. A handle is not thread-safe: every worker thread
creates its own Model. Close what you open (or use 'with'); __del__ is only a fallback.
"""
import ctypes
import importlib.machinery
import os
from dataclasses import dataclass

# The maximum copy numbers the engine is built for: one library (_fstengine<max_cn>*.so) and one
# model file (medicc/objects, next to this package) each
OBJECTS = os.path.join(os.path.dirname(os.path.dirname(os.path.realpath(__file__))), 'objects')
PARTS_FILES = {8: os.path.join(OBJECTS, 'ancestral_parts_8.txt'),
               16: os.path.join(OBJECTS, 'ancestral_parts.txt')}
MAX_CNS = tuple(PARTS_FILES)
PARTS_FILE = PARTS_FILES[16]
DEFAULT_MAX_CN = 16
# Copy numbers as one character each (medicc.tools.CN_SYMBOLS: 0-9, a-g), chromosomes separated by X
SYMBOLS = {max_cn: set('0123456789abcdefg'[:max_cn + 1] + 'X') for max_cn in MAX_CNS}

_libraries = {}

@dataclass(frozen=True)
class ModelConfig:
    """Selects the model. Frozen, so it can be hashed and sent to worker processes.

    ''no_wgd'' restricts the model to A (losses followed by gains, no WGD).
    ''total_copy_numbers'' only states the data mode; the model is the same
    ''max_cn'' is the maximum copy number, 8 or 16: copy numbers go from 0 to max_cn and a WGD
    doubles copy numbers up to max_cn / 2 (no WGD while any copy number is above that). The two
    values are different models: 8 is faster, but not the 16 model on data capped at 8.
    """
    total_copy_numbers: bool = False
    no_wgd: bool = False
    max_cn: int = DEFAULT_MAX_CN

    def __post_init__(self):
        for name in ('total_copy_numbers', 'no_wgd'):
            if not isinstance(getattr(self, name), bool):
                raise ValueError(f"{name} must be a boolean.")
        if isinstance(self.max_cn, bool) or self.max_cn not in MAX_CNS:
            raise ValueError(f"max_cn must be one of {', '.join(map(str, MAX_CNS))}.")

def library(max_cn=DEFAULT_MAX_CN):
    """Load _fstengine<max_cn>*.so (next to this file) once per process and declare the C signatures."""
    if max_cn in _libraries:
        return _libraries[max_cn]
    directory = os.path.dirname(os.path.realpath(__file__))
    # setup.py names it e.g. _fstengine16.cpython-312-x86_64-linux-gnu.so; a hand build _fstengine16.so
    paths = [os.path.join(directory, f'_fstengine{max_cn}' + suffix)
             for suffix in importlib.machinery.EXTENSION_SUFFIXES]
    paths = [path for path in paths if os.path.isfile(path)]
    if not paths:
        raise RuntimeError(f"The fstengine for maximum copy number {max_cn} is not built. "
                           "Run 'python setup.py build_ext --inplace' or reinstall MEDICC2.")
    lib = ctypes.CDLL(paths[0])
    # Without these declarations ctypes assumes every argument and result is a C int:
    # a 64-bit pointer would be cut to 32 bits, a double read as garbage
    #  short aliases: p = void*, i = int, s = char*, d = double
    p, i, s, d = ctypes.c_void_p, ctypes.c_int, ctypes.c_char_p, ctypes.c_double

    signatures = { # (return type, [argument type])
        'am_error': (s, []),
        'fstengine_load': (p, [s, i]),
        'am_free': (None, [p]),
        'am_string': (p, [s]),
        'am_drop': (None, [p]),
        'am_offset': (d, [p]),
        'fstengine_join': (p, [p, p, p]),
        'fstengine_resolve': (s, [p, s, p, ctypes.POINTER(d)]),
        'fstengine_score': (d, [p, s, s, i]),
        'fstengine_branch_score': (d, [p, s, s, ctypes.POINTER(i)]),
        'fstengine_history': (s, [p, s, s]),
        'fstengine_history_from_score': (s, [p, s, s, d, i]),
        'fstengine_clear': (None, [p]),
        'fstengine_finish_row': (None, [p]),
    }
    for name, (result, arguments) in signatures.items():
        function = getattr(lib, name)
        function.restype = result
        function.argtypes = arguments
    _libraries[max_cn] = lib
    return lib

class Message:
    """Owner of one engine message: the optimal profiles of a tree node, and their cost."""
    """The Python Message doesn't hold the message. It holds a ticket to it. The real Message (fst, offset, length) 
    lives in C++ memory, and Python keeps only its address in self.handle."""

    def __init__(self, model, handle):
        if not handle: # the C function returned nullptr
            raise RuntimeError(model.lib.am_error().decode())
        self.model = model
        self.handle = handle

    @property
    def offset(self):
        self.check_open()
        return self.model.lib.am_offset(self.handle)

    def check_open(self):
        if not self.handle:
            raise ValueError("Closed message.")

    def close(self):
        if getattr(self, 'handle', None):
            self.model.lib.am_drop(self.handle)
            self.handle = None

    def __del__(self):
        self.close()


class Model:
    """One engine handle. Use it as a context manager to release it deterministically."""

    def __init__(self, config=None):
        self.config = config or ModelConfig()
        if not isinstance(self.config, ModelConfig):
            raise TypeError("config must be a medicc.fstengine.ModelConfig.")
        self.handle = None
        self.lib = library(self.config.max_cn)
        self.handle = self.lib.fstengine_load(PARTS_FILES[self.config.max_cn].encode(), self.config.no_wgd)
        if not self.handle:
            raise RuntimeError(self.lib.am_error().decode())

    def check_open(self):
        if not self.handle:
            raise ValueError("Closed model.")

    def check_profile(self, profile):
        if not isinstance(profile, str) or not set(profile) <= SYMBOLS[self.config.max_cn]:
            raise ValueError(f"Expected a string of copy numbers 0..{self.config.max_cn} "
                             "(one symbol each: 0-9, a-g) and separators X.")

    def check_message(self, message):
        if not isinstance(message, Message):
            raise TypeError("Expected an fstengine message.")
        message.check_open()

    def string(self, profile):
        """Return the message that accepts only profile at cost 0."""
        self.check_open()
        self.check_profile(profile)
        return Message(self, self.lib.am_string(profile.encode()))

    def join(self, left, right):
        """Return the message of all minimum-cost common ancestors of two child messages."""
        self.check_open()
        self.check_message(left)
        self.check_message(right)
        return Message(self, self.lib.fstengine_join(self.handle, left.handle, right.handle))

    def resolve(self, parent, child):
        """Return (one optimal child profile, cost of the branch plus the child subtree).

        Raises RuntimeError if no child profile is reachable from ``parent``.
        """
        self.check_open()
        self.check_profile(parent)
        self.check_message(child)
        cost = ctypes.c_double()
        profile = self.lib.fstengine_resolve(self.handle, parent.encode(), child.handle, ctypes.byref(cost))

        if profile is None:
            raise RuntimeError(self.lib.am_error().decode())
        return profile.decode(), cost.value

    def score(self, x, y, directed=False):
        """Return the native score of two profiles of the same layout.

        Args:
            x (str), y (str): Copy-number profiles, chromosomes separated by X.
            directed (bool): If True, the branch score from parent x to child y;
                otherwise the symmetric distance (x and y descend from a common ancestor).

        Returns:
            float: The score; inf if y cannot be reached.

        Raises:
            ValueError: If the profiles are invalid or their layouts differ.
        """
        self._check_pair(x, y)
        value = self.lib.fstengine_score(self.handle, x.encode(), y.encode(), directed)
        if value < 0:
            raise RuntimeError(self.lib.am_error().decode())
        return value

    def _check_pair(self, x, y):
        self.check_open()
        self.check_profile(x)
        self.check_profile(y)
        if len(x) != len(y) or any((a == 'X') != (b == 'X') for a, b in zip(x, y)):
            raise ValueError("Profiles have different chromosome layouts.")

    def branch_score(self, parent, child):
        """Return (directed score, fewest WGDs attaining it), or (inf, None) if unreachable."""
        self._check_pair(parent, child)
        count = ctypes.c_int()
        score = self.lib.fstengine_branch_score(self.handle, parent.encode(), child.encode(), ctypes.byref(count))
        if score < 0:
            raise RuntimeError(self.lib.am_error().decode())
        return score, count.value if count.value >= 0 else None

    def history(self, parent, child, *, branch_score=None):
        """Return one minimum-cost ordered event history from ``parent`` to ``child``.

        Pass the result of ``branch_score(parent, child)`` for the same profiles
        and model to reuse its optimum during tracing.

        Returns:
            tuple: (score, stages) where stages is a list of dicts with the keys
            'type' ('loss', 'gain' or 'wgd'), 'before' and 'after' (profiles).

        Raises:
            RuntimeError: If no finite history exists.
        """
        self.check_open()
        self.check_profile(parent)
        self.check_profile(child)
        if branch_score is None:
            text = self.lib.fstengine_history(self.handle, parent.encode(), child.encode())
        else:
            score, count = branch_score
            if count is None:
                raise RuntimeError("No finite directed history.")
            if count not in range(3):
                raise ValueError("Expected a WGD count of 0, 1, or 2.")
            text = self.lib.fstengine_history_from_score(self.handle, parent.encode(), child.encode(), score, count)
        if text is None:
            raise RuntimeError(self.lib.am_error().decode())
        lines = text.decode().splitlines()
        return float(lines[0]), [dict(zip(('type', 'before', 'after'), line.split('\t')))
                                 for line in lines[1:]]


    def _finish_row(self):
        """Release row-local FSTs; keep the bounded exact-score cache (the scheduler, per row)."""
        self.check_open()
        self.lib.fstengine_finish_row(self.handle)

    def clear(self):
        """Release all caches of this handle (answers stay the same)."""
        self.check_open()
        self.lib.fstengine_clear(self.handle)

    def close(self):
        if getattr(self, 'handle', None):
            self.lib.am_free(self.handle)
            self.handle = None

    def __del__(self):
        self.close()

    def __enter__(self):
        self.check_open()
        return self

    def __exit__(self, *exc):
        self.close()
