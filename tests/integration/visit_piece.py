# SPDX-License-Identifier: Apache-2.0
"""Read the binary cell-centre pieces produced by the v0.4 VisIt writer."""
import io
import math
import struct


def read_piece(path):
    stream = io.BytesIO(path.read_bytes())

    def line():
        return stream.readline().decode('ascii').strip()

    def values(count, width, dtype):
        code, size = {'double': ('d', 8), 'unsigned_char': ('B', 1)}[dtype]
        data = stream.read(count * width * size)
        assert len(data) == count * width * size and stream.read(1) == b'\n'
        samples = list(struct.iter_unpack('>' + str(width) + code, data))
        assert all(math.isfinite(v) for row in samples for v in row)
        return samples

    assert line() == '# vtk DataFile Version 3.0'
    reference = float(line().split('p_ref=')[1])
    assert math.isfinite(reference) and reference > 0
    assert line() == 'BINARY' and line() == 'DATASET STRUCTURED_GRID'
    shape = line().split()
    assert shape[0] == 'DIMENSIONS' and len(shape) == 4
    count = 1
    for dim in shape[1:]:
        assert int(dim) > 0
        count *= int(dim)
    assert line() == 'POINTS {} double'.format(count)
    xyz = values(count, 3, 'double')
    assert line() == 'POINT_DATA {}'.format(count)
    fields = {}
    while stream.tell() < len(stream.getbuffer()):
        words = line().split()
        if words[0] == 'FIELD':
            assert words == ['FIELD', 'FieldData', '1']
            name, width, points, dtype = line().split()
            assert int(points) == count
        elif words[0] == 'VECTORS':
            _, name, dtype = words
            width = 3
        else:
            assert words[0] == 'SCALARS' and line() == 'LOOKUP_TABLE default'
            _, name, dtype, width = words
        assert name not in fields and int(width) > 0
        assert dtype == ('unsigned_char' if name == 'vtkGhostType' else 'double')
        fields[name] = values(count, int(width), dtype)
    assert set(fields['vtkGhostType']) <= {(0,), (1,)}
    return reference, xyz, fields
