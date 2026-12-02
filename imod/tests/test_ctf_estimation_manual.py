# **************************************************************************
# *
# * Manual CTF estimation: what the GUI runs for a tilt series, and the
# * output made when it is closed.
# *
# **************************************************************************

import unittest
from unittest import mock

from imod.protocols.protocol_ctfEstimation_manual import ProtImodManualCtfEstimation


class _Ts:
    def __init__(self, tsId):
        self._tsId = tsId

    def getTsId(self):
        return self._tsId


class TestManualCtfEstimation(unittest.TestCase):
    def test_TheGuiConvertsAndEstimatesTheTiltSeriesItIsGiven(self):
        prot = mock.Mock()
        prot.getExpectedDefocus.return_value = {'TS_01': 2.5}

        ProtImodManualCtfEstimation.runAllSteps(prot, _Ts('TS_01'))

        prot.convertInStep.assert_called_once_with('TS_01')
        prot.ctfEstimation.assert_called_once_with('TS_01', {'TS_01': 2.5})

    def test_ClosingTheGuiRegistersEveryTiltSeriesInANewSet(self):
        prot = mock.Mock()
        prot.OUTPUT_PREFIX = 'CTFTomoSeries'
        prot._getOutputSuffix.return_value = 2
        prot.getInputTsSet.return_value.getTSIds.return_value = ['TS_01', 'TS_02']

        ProtImodManualCtfEstimation.createOutput(prot)

        self.assertEqual([mock.call('TS_01', 'CTFTomoSeries2'), mock.call('TS_02', 'CTFTomoSeries2')],
                         prot.createOutputStep.call_args_list)
        prot.closeOutputSetsStep.assert_called_once_with('CTFTomoSeries2')


if __name__ == '__main__':
    unittest.main()
