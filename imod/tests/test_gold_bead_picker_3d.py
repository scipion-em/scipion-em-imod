# **************************************************************************
# *
# * Gold bead picker 3D: a tomogram where no bead is found, or whose beads
# * cannot be registered, is left out and picked again on Continue.
# *
# **************************************************************************

import os
import tempfile
import threading
import unittest
from unittest import mock

from imod.protocols.protocol_goldBeadPicker3d import ProtImodGoldBeadPicker3d


class _Tomo:
    def __init__(self, tsId):
        self._tsId = tsId

    def getTsId(self):
        return self._tsId

    def getFileName(self):
        return '/data/%s.mrc' % self._tsId


class _Harness:
    pickGoldBeadsStep = ProtImodGoldBeadPicker3d.pickGoldBeadsStep
    createOutputStep = ProtImodGoldBeadPicker3d.createOutputStep
    formatGoldBead3DCoordinatesList = staticmethod(ProtImodGoldBeadPicker3d.formatGoldBead3DCoordinatesList)
    _stepResultPath = ProtImodGoldBeadPicker3d._stepResultPath
    _stepResultFile = ProtImodGoldBeadPicker3d._stepResultFile
    _prepareFailedForRetry = ProtImodGoldBeadPicker3d._prepareFailedForRetry

    def __init__(self, root, xyzLines=None, published=()):
        self._root = root
        self._xyzLines = xyzLines
        self._published = set(published)
        self.tomoDict = {'TS_01': _Tomo('TS_01'), 'TS_02': _Tomo('TS_02')}
        self.failedItems = []
        self.failed = []
        self.publishedCoords = {}
        self._lock = threading.Lock()
        self.beadDiameter = mock.Mock(get=lambda: 18)
        self.minRelativeStrength = mock.Mock(get=lambda: 0.05)
        self.minSpacing = mock.Mock(get=lambda: 0.9)
        self.beadsColor = mock.Mock(get=lambda: 0)
        self._dropFailedOutputs = mock.Mock()

    def _getExtraPath(self, *paths):
        return os.path.join(self._root, 'extra', *paths)

    def getExtraOutFile(self, tsId, suffix=None, ext=None):
        return self._getExtraPath('%s.%s' % (tsId, ext))

    def genTsPaths(self, tsId):
        os.makedirs(self._getExtraPath(), exist_ok=True)

    def runProgram(self, program, params):
        if program == 'model2point' and self._xyzLines is not None:
            with open(params['-OutputFile'], 'w') as f:
                f.write(self._xyzLines)

    def addToOutFailedSet(self, tomo):
        self.failed.append(tomo.getTsId())

    def _publishCoordinates(self, tomo, coordList):
        self.publishedCoords[tomo.getTsId()] = coordList

    def _publishedTsIds(self):
        return set(self._published)


class TestATomogramWithoutBeadsIsLeftOut(unittest.TestCase):
    def test_NoBeadFoundIsAFailure(self):
        with tempfile.TemporaryDirectory() as tmp:
            prot = _Harness(tmp, xyzLines='\n')

            with self.assertLogs('imod.protocols.protocol_goldBeadPicker3d', 'WARNING') as logs:
                result = prot.pickGoldBeadsStep('TS_01')
            prot.createOutputStep('TS_01')

        self.assertIsNone(result, "Without a result file Continue picks again.")
        self.assertIn('found no gold beads', '\n'.join(logs.output))
        self.assertEqual(['TS_01'], prot.failed)
        self.assertEqual({}, prot.publishedCoords)

    def test_FoundBeadsArePublished(self):
        with tempfile.TemporaryDirectory() as tmp:
            prot = _Harness(tmp, xyzLines='1 2 3\n4 5 6\n')

            self.assertTrue(os.path.exists(prot.pickGoldBeadsStep('TS_01')))
            self.assertTrue(os.path.exists(prot.createOutputStep('TS_01')))

        self.assertEqual({'TS_01': [[1.0, 2.0, 3.0], [4.0, 5.0, 6.0]]}, prot.publishedCoords)
        self.assertEqual([], prot.failed)

    def test_AMissingCoordinatesFileGoesToTheFailedSet(self):
        with tempfile.TemporaryDirectory() as tmp:
            prot = _Harness(tmp)

            self.assertIsNone(prot.createOutputStep('TS_01'))

        self.assertEqual(['TS_01'], prot.failed)


class TestContinuePicksAgainWhatFailed(unittest.TestCase):
    def test_OnlyTheStepsOfTheUnpublishedTomogramsRunAgain(self):
        with tempfile.TemporaryDirectory() as tmp:
            prot = _Harness(tmp, published=['TS_01'])
            markers = {}
            for tsId in prot.tomoDict:
                for kind in ('pick', 'output'):
                    name = '%s_%s' % (kind, tsId)
                    markers[name] = prot._stepResultFile(name)
            markers['close'] = prot._stepResultFile('close')

            prot._prepareFailedForRetry()

            remaining = {name for name, path in markers.items() if os.path.exists(path)}

        self.assertEqual({'pick_TS_01', 'output_TS_01'}, remaining,
                         "TS_02 is not published: its steps, and the closing one, run again.")
        prot._dropFailedOutputs.assert_called_once()


if __name__ == '__main__':
    unittest.main()
