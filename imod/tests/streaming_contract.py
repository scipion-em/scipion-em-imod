# **************************************************************************
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 3 of the License, or
# * (at your option) any later version.
# *
# * This program is distributed in the hope that it will be useful,
# * but WITHOUT ANY WARRANTY; without even the implied warranty of
# * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# * GNU General Public License for more details.
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# **************************************************************************
"""Streaming contracts shared by the IMOD protocols that process a Set of tilt series.

Each protocol gets them by subclassing ImodStreamingContract and saying how it is built and what its IMOD
program leaves on disk. The generator runs on a real project with real Sets, with the step scheduling and the
poll sleep intercepted, so neither IMOD nor an external dataset is needed.
"""
import json
import os
import unittest
from unittest import mock

import mrcfile
import numpy as np

import pyworkflow.protocol.constants as cons
from pyworkflow.protocol.protocol import FunctionStep
from tomo.tests.protocol_test_utils import SyntheticInputsTest, countReads, HiddenItems
from imod.constants import OUTPUT_TILTSERIES_NAME, OUTPUT_TS_FAILED_NAME
from imod.protocols.protocol_base import IN_TS_SET
from imod.protocols import protocol_base


class ImodStreamingContract(SyntheticInputsTest):
    """Subclasses set PROTOCOL and, when they differ from the defaults, the rest of the class attributes."""
    PROTOCOL = None
    PARAMS = {}
    INPUT_PARAM = IN_TS_SET
    OUTPUT = OUTPUT_TILTSERIES_NAME
    FAILED_OUTPUT = OUTPUT_TS_FAILED_NAME
    OUTPUT_STEP = 'createOutputStep'
    CLOSE_STEP = 'closeOutputSetsStep'

    @classmethod
    def setUpClass(cls):
        if cls.PROTOCOL is None:
            raise unittest.SkipTest('Abstract streaming contract, run through the protocol subclasses')
        super().setUpClass()

    # --------------------------- hooks ---------------------------
    def _programRan(self, prot, tsId):
        """Leave on disk what the IMOD program of the protocol writes for tsId. By default, the output stack."""
        os.makedirs(prot._getExtraPath(tsId), exist_ok=True)
        with mrcfile.new(prot.getExtraOutFile(tsId), overwrite=True) as mrc:
            mrc.set_data(np.zeros((3, 16, 16), dtype=np.float32))

    # --------------------------- fixtures ---------------------------
    def _newProtocol(self, tilts, closed=True):
        prot = self.proj.newProtocol(self.PROTOCOL, **self.PARAMS)
        getattr(prot, self.INPUT_PARAM).copy(self._tsSet('input', tilts, aligned=True, closed=closed))
        self.proj.saveProtocol(prot)
        prot.makePathsAndClean()
        prot._initialize()
        return prot

    def _runImodGenerator(self, prot, onPoll=None):
        """The tsIds the generator scheduled output steps for, and whether it closed the outputs."""
        scheduled, closed = self._runGenerator(prot, protocol_base, self.OUTPUT_STEP, self.CLOSE_STEP, onPoll=onPoll)
        return [arg if isinstance(arg, str) else arg.getTsId() for arg, *_ in scheduled], closed

    def _published(self, prot, name=None):
        output = getattr(prot, name or self.OUTPUT, None)
        return sorted(item.getTsId() for item in output) if output else []

    def _publishOutput(self, prot, tsId):
        """Run the output step of tsId as the generator schedules it, after its program ran."""
        self._programRan(prot, tsId)
        self._runImodGenerator(prot)
        prot.tsIdReadList = []
        for func, args in self.workSteps:
            if args[0] == tsId:
                func(*args)

    # ---------------------------- tests -----------------------------
    def testAnEmptyTiltSeriesDoesNotKeepTheRunPolling(self):
        prot = self._newProtocol({'TS_01': 3, 'TS_02': 0})

        scheduled, closed = self._runImodGenerator(prot)

        self.assertEqual(scheduled, ['TS_01'])
        self.assertTrue(closed, "The input is closed and nothing else can be processed: the outputs must be closed.")

    def testContinueProcessesAgainWhatFailedButNotWhatWasPublished(self):
        prot = self._newProtocol({'TS_01': 3, 'TS_02': 3, 'TS_03': 3})
        self._publishOutput(prot, 'TS_01')
        prot.addToOutFailedSet(prot._getInputTs('TS_02'))

        # What Continue rebuilds: the same run with every in-memory state lost
        prot.tsIdReadList, prot.failedItems = [], []
        prot.__dict__.pop('_failedOutputsDropped', None)  # a new execution
        scheduled, closed = self._runImodGenerator(prot)

        self.assertEqual(sorted(scheduled), ['TS_02', 'TS_03'],
                         "A published tilt series is not processed again; a failed one is.")
        self.assertIsNone(getattr(prot, self.FAILED_OUTPUT, None),
                          "The failed output of the earlier run is dropped: it is made again with what fails now.")
        self.assertTrue(closed)

    def testARepeatedOutputStepPublishesOnce(self):
        prot = self._newProtocol({'TS_01': 3})
        self._programRan(prot, 'TS_01')
        self._runImodGenerator(prot)
        func, args = self.workSteps[0]

        # The step published and is run again (it was not marked as finished before a crash)
        func(*args)
        func(*args)

        self.assertEqual(self._published(prot), ['TS_01'])

    def testTheStepsRunFromTheirPersistedArguments(self):
        prot = self._newProtocol({'TS_01': 3})
        steps = []

        def insert(func, *args, **kwargs):
            steps.append((func, args))
            return len(steps)

        with mock.patch.object(prot, '_insertFunctionStep', side_effect=insert), \
                mock.patch.object(protocol_base.time, 'sleep'):
            prot.stepsGeneratorStep()

        # Continue only has what each step stored, not the objects it was created with
        firstArgs = {func.__name__: json.loads(FunctionStep(func, func.__name__, *args).argsStr.get())[0]
                     for func, args in steps if func.__name__ != self.CLOSE_STEP}
        self.assertEqual(set(firstArgs.values()), {'TS_01'}, "Some steps store objects instead of the tsId: %s" % firstArgs)

    def testAFailedRunStopsTheGeneratorWithoutClosingTheOutputs(self):
        prot = self._newProtocol({'TS_01': 3})
        prot.setStatus(cons.STATUS_FAILED)

        scheduled, closed = self._runImodGenerator(prot)

        self.assertEqual(scheduled, [], "The executor is already joining the generator: it must not schedule more work.")
        self.assertFalse(closed)

    def testPollingOnlyReadsTheTiltSeriesItHasNotSeen(self):
        prot = self._newProtocol({'TS_01': 3}, closed=False)
        patch, read = countReads(prot.getInputTsSet())

        def produce(polls):
            if polls == 4:  # TS_02 arrives after a few idle polls and the producer closes
                self._appendTs('input', {'TS_02': 3})

        with patch:
            scheduled, closed = self._runImodGenerator(prot, onPoll=produce)

        self.assertEqual(sorted(scheduled), ['TS_01', 'TS_02'])
        self.assertTrue(closed)
        self.assertEqual(sorted(read), [1, 2], "Every poll re-read the whole input instead of only the tilt series not seen yet.")

    def testATiltSeriesVisibleAfterLaterOnesIsStillProcessed(self):
        prot = self._newProtocol({'TS_01': 3, 'TS_02': 3}, closed=False)
        # TS_01 (id 1) becomes visible only after TS_02 (id 2) was seen
        patch, read = countReads(prot.getInputTsSet(), hideOnce=[1])

        def close(polls):
            if polls == 1:
                self._appendTs('input', {})

        with patch:
            scheduled, closed = self._runImodGenerator(prot, onPoll=close)

        self.assertEqual(sorted(scheduled), ['TS_01', 'TS_02'], "The late tilt series was never processed.")
        self.assertTrue(closed)

    def testAClosedInputIsWaitedForUntilAllItsItemsAreVisible(self):
        prot = self._newProtocol({'TS_01': 3, 'TS_02': 3})
        # The producer closed declaring two tilt series, but TS_02 becomes visible two polls later
        with HiddenItems(prot.getInputTsSet(), [2]) as hidden:
            scheduled, closed = self._runImodGenerator(prot, onPoll=lambda polls: polls == 2 and hidden.show())

        self.assertEqual(sorted(scheduled), ['TS_01', 'TS_02'], "The outputs were closed before TS_02 was visible.")
        self.assertTrue(closed)

    def testAClosedInputThatNeverShowsAllItsItemsFails(self):
        prot = self._newProtocol({'TS_01': 3, 'TS_02': 3})

        with HiddenItems(prot.getInputTsSet(), [2]):
            with self.assertRaisesRegex(RuntimeError, 'not coming', msg="TS_02 was silently left out."):
                self._runImodGenerator(prot)
