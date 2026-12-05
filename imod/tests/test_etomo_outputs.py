# **************************************************************************
# *
# * etomo: a tilt series whose outputs cannot be registered does not leave
# * out the others, and the outputs are always closed.
# *
# **************************************************************************

import unittest
from unittest import mock

from imod.protocols.protocol_etomo import ProtImodEtomo


class _Ts:
    def __init__(self, tsId):
        self._tsId = tsId

    def getTsId(self):
        return self._tsId


def _protocol(brokenTsIds, outputs=()):
    """ Nothing was made by etomo for any tilt series; the broken ones raise while registered. """
    prot = mock.Mock()
    prot.getInputTsSet.return_value = [_Ts('TS_01'), _Ts('TS_02')]
    registered = []

    def getExtraOutFile(tsId, suffix=None, ext=None):
        if tsId in brokenTsIds:
            raise RuntimeError("unreadable %s" % tsId)
        registered.append(tsId)
        return '/nonexistent/%s_%s.%s' % (tsId, suffix, ext)

    prot.getExtraOutFile.side_effect = getExtraOutFile
    prot._getExtraPath.side_effect = lambda *paths: '/nonexistent/' + '/'.join(paths)
    prot.iterOutputAttributes.side_effect = lambda: iter(outputs)
    return prot, registered


class TestEtomoRegistersEachTiltSeries(unittest.TestCase):
    def test_ABrokenTiltSeriesDoesNotStopTheOthers(self):
        prot, registered = _protocol({'TS_01'}, outputs=[('FullTomograms', mock.Mock())])

        with self.assertLogs('imod.protocols.protocol_etomo', 'ERROR'):
            ProtImodEtomo.createOutput(prot)

        self.assertIn('TS_02', registered)
        prot._closeOutputSet.assert_called_once()

    def test_NothingRegisteredFailsTheRunButClosesTheOutputs(self):
        prot, _ = _protocol({'TS_01', 'TS_02'})

        with self.assertLogs('imod.protocols.protocol_etomo', 'ERROR'):
            with self.assertRaisesRegex(Exception, "could not be registered"):
                ProtImodEtomo.createOutput(prot)

        prot._closeOutputSet.assert_called_once()

    def test_TiltSeriesNotProcessedInTheGuiAreNoFailure(self):
        prot, _ = _protocol(set())

        ProtImodEtomo.createOutput(prot)

        prot._closeOutputSet.assert_called_once()


if __name__ == '__main__':
    unittest.main()
