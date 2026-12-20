"""ctypes wrapper of the fstengine C++ engine (medicc/fstengine/src).

Each Model owns one engine handle. A handle is not thread-safe: every worker thread
creates its own Model. Close what you open (or use 'with'); __del__ is only a fallback.
"""
import ctypes
import importlib.machinery
import os
from dataclasses import dataclass

# medicc/objects/ancestral_parts.txt, next to this package
PARTS_FILE = os.path.join(os.path.dirname(os.path.dirname(os.path.realpath(__file__))),
                          'objects', 'ancestral_parts.txt')
SYMBOLS = set('012345678X')

_library = None

@dataclass(frozen=True)
class ModelConfig:
    """Selects the model. Frozen, so it can be hashed and sent to worker processes.

    ''no_wgd'' excludes whole-genome doubling, retaining local events.
    ''total_copy_numbers'' only states the data mode; the model is the same
    ''capped_wgd'' True: a WGD maps c -> min(2c, 8) (default). False: a WGD maps
    0..4 -> 0, 2, 4, 6, 8 and is impossible while any copy number is 5..8.
    ''x2_gain'' True (expert option): on top of the +1 gain there is an alternative x2 gain, the same
    interval event as a +1 gain (one chromosome, cost 1) that doubles every copy number inside
    (c -> 2c, capped like the WGD). Up to two x2 gains can cover a segment between WGDs, with
    losses and +1 gains before, between and after them (B = A S A S A instead of A).
    """
    total_copy_numbers: bool = False
    no_wgd: bool = False
    capped_wgd: bool = True
    x2_gain: bool = False

    def __post_init__(self):
        for name in ('total_copy_numbers', 'no_wgd', 'capped_wgd', 'x2_gain'):
            if not isinstance(getattr(self, name), bool):
                raise ValueError(f"{name} must be a boolean.")

def library():
    """Load _fstengine*.so (next to this file) once per process and declare the C signatures."""
    global _library
    if _library is not None:
        return _library
    directory = os.path.dirname(os.path.realpath(__file__))
    # setup.py names it e.g. _fstengine.cpython-312-x86_64-linux-gnu.so; the hand build _fstengine.so
    paths = [os.path.join(directory, '_fstengine' + suffix)
             for suffix in importlib.machinery.EXTENSION_SUFFIXES]
    paths = [path for path in paths if os.path.isfile(path)]
    if not paths:
        raise RuntimeError("The fstengine is not built. "
                           "Run 'python setup.py build_ext --inplace' or reinstall MEDICC2.")
    lib = ctypes.CDLL(paths[0])
    # Without these declarations ctypes assumes every argument and result is a C int:
    # a 64-bit pointer would be cut to 32 bits, a double read as garbage
    #  short aliases: p = void*, i = int, s = char*, d = double
    p, i, s, d = ctypes.c_void_p, ctypes.c_int, ctypes.c_char_p, ctypes.c_double

    size = ctypes.c_size_t
    signatures = { # (return type, [argument type])
        'am_error': (s, []),
        'fstengine_load': (p, [s, i, i]),
        'fstengine_load_with_passes': (p, [s, i, i, i]),
        'am_free': (None, [p]),
        'am_string': (p, [s]),
        'am_drop': (None, [p]),
        'am_offset': (d, [p]),
        'fstengine_join': (p, [p, p, p]),
        'fstengine_resolve': (s, [p, s, p, ctypes.POINTER(d)]),
        'fstengine_score': (d, [p, s, s, i]),
        'fstengine_matrix': (p, [ctypes.POINTER(s), size, i, ctypes.POINTER(size)]),
        'fstengine_matrix_free': (None, [p]),
        'fstengine_matrix_row': (i, [p, p, size, size, size, ctypes.POINTER(d)]),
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
    _library = lib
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
        self.lib = library()
        self.handle = self.lib.fstengine_load_with_passes(
            PARTS_FILE.encode(), self.config.no_wgd, self.config.capped_wgd, self.config.x2_gain)
        if not self.handle:
            raise RuntimeError(self.lib.am_error().decode())

    def check_open(self):
        if not self.handle:
            raise ValueError("Closed model.")

    @staticmethod
    def check_profile(profile):
        if not isinstance(profile, str) or not set(profile) <= SYMBOLS:
            raise ValueError("Expected a string of copy numbers 0..8 and separators X.")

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
            'type' ('loss', 'gain', 'wgd', or 'gain_x2' with x2_gain), 'before' and 'after'
            (profiles).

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


class _PairMatrix:
    """One prepared distance matrix. Close after all worker threads have joined."""

    def __init__(self, profiles, config):
        self.lib = library()
        self.n = len(profiles)
        for word in profiles:
            Model.check_profile(word)
        words = (ctypes.c_char_p * self.n)(*(s.encode('ascii') for s in profiles))
        self.longest = (ctypes.c_size_t * self.n)()
        self.handle = self.lib.fstengine_matrix(words, self.n, config.capped_wgd, self.longest)
        if not self.handle:
            raise ValueError(self.lib.am_error().decode())

    def row(self, model, i, start, step):
        model.check_open()
        if not self.handle or not 0 <= i < start < self.n or step <= 0:
            raise ValueError("Invalid pair matrix job.")
        result = (ctypes.c_double * len(range(start, self.n, step)))()
        if self.lib.fstengine_matrix_row(self.handle, model.handle, i, start, step, result):
            raise RuntimeError(self.lib.am_error().decode())
        return result

    def close(self):
        if self.handle:
            self.lib.fstengine_matrix_free(self.handle)
            self.handle = None
