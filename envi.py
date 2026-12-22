"""Read the flat binary files with ENVI headers written by PolSARpro and SNAP."""
import os
import re
import numpy as np

TYPES = {'4': 'f4', '5': 'f8', '6': 'c8', '9': 'c16'}


def read_envi(path):
    hdr = path + '.hdr'
    if not os.path.exists(hdr):
        hdr = os.path.splitext(path)[0] + '.hdr'
    text = open(hdr).read().lower()

    def get(key, default=None):
        m = re.search(r'^\s*' + key + r'\s*=\s*(\S+)', text, re.M)
        return m.group(1) if m else default

    if int(get('bands', '1')) != 1:
        raise ValueError(path + ' has more than one band')
    order = '>' if get('byte order', '0') == '1' else '<'
    shape = int(get('lines')), int(get('samples'))
    data = np.fromfile(path, dtype=order + TYPES[get('data type')],
                       offset=int(get('header offset', '0')))
    data = data.reshape(shape)
    return data.astype(data.dtype.newbyteorder('='))
