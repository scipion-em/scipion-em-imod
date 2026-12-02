# **************************************************************************
# *
# * Authors:     Scipion Team (scipion@cnb.csic.es) [1]
# *
# * [1] Centro Nacional de Biotecnologia, CSIC, Spain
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
# * You should have received a copy of the GNU General Public License
# * along with this program; if not, write to the Free Software
# * Foundation, Inc., 59 Temple Place, Suite 330, Boston, MA
# * 02111-1307  USA
# *
# *  All comments concerning this program package may be sent to the
# *  e-mail address 'scipion@cnb.csic.es'
# *
# *****************************************************************************
import logging
import traceback
from os.path import exists
from typing import List

import pyworkflow.protocol.params as params
from imod.protocols.protocol_fiducialModel import MODEL2POINT_PROGRAM
from pyworkflow.object import Pointer, Set
from pyworkflow.protocol import STEPS_PARALLEL
from pyworkflow.utils import Message, cyanStr, redStr, yellowStr, makePath, cleanPath
from pyworkflow.utils.retry_streaming import retry_on_sqlite_lock
from tomo.objects import SetOfCoordinates3D, Coordinate3D, SetOfTomograms
import tomo.constants as constants
from imod.protocols import ProtImodBase
from imod.constants import XYZ_EXT, MOD_EXT, OUTPUT_COORDINATES_3D_NAME, OUTPUT_TOMOS_FAILED_NAME

logger = logging.getLogger(__name__)

FINDBEADS3D_PROGRAM = 'findbeads3d'

# Beads color options
DARK_BEADS = 0
LIGHT_BEADS = 1

STEP_RESULTS_DIR = 'STEP_RESULTS'


class ProtImodGoldBeadPicker3d(ProtImodBase):
    """
    3-dimensional gold bead picker using the IMOD procedure.
    More info:
        https://bio3d.colorado.edu/imod/doc/man/findbeads3d.html
    """

    _label = 'Gold bead picker 3D'
    _possibleOutputs = {OUTPUT_COORDINATES_3D_NAME: SetOfCoordinates3D,
                        OUTPUT_TOMOS_FAILED_NAME: SetOfTomograms}
    stepsExecutionMode = STEPS_PARALLEL

    # -------------------------- DEFINE param functions -----------------------
    def _defineParams(self, form):
        form.addSection(Message.LABEL_INPUT)
        super().addInTomoSetFormParam(form)
        form.addParam('beadDiameter',
                      params.FloatParam,
                      label='Fiducials diameter (px)',
                      default=18,
                      help="Diameter of beads in pixels.")
        form.addParam('beadsColor',
                      params.EnumParam,
                      choices=['Dark', 'Light'],
                      label='Bead contrast',
                      default='0',
                      display=params.EnumParam.DISPLAY_HLIST,
                      help='Contrast of the gold beads:\n'
                           '-Dark: beads are dark on light background.\n'
                           '-Light: beads are light on dark background.')
        form.addParam('minRelativeStrength',
                      params.FloatParam,
                      expertLevel=params.LEVEL_ADVANCED,
                      label='Minimum relative strength',
                      default=0.05,
                      help='Minimum relative peak strength for keeping a '
                           'peak in the analysis.  The square root of the '
                           'specified value is used for comparing with the '
                           'square root of peak strength, for compatibility '
                           'with existing command files. The default is 0.05, '
                           'which corresponds to a relative square root peak '
                           'strength of 0.22. Too many weak peaks can prevent '
                           'a dip from showing up in the smoothed histogram '
                           'of strengths.  If the program fails to find a '
                           'histogram dip, one strategy is to try raising '
                           'this value.')
        form.addParam('minSpacing',
                      params.FloatParam,
                      expertLevel=params.LEVEL_ADVANCED,
                      label='Minimum spacing',
                      default=0.9,
                      help='Minimum spacing between peaks as a fraction of '
                           'the bead size. When two peaks are closer '
                           'than this distance apart, the weaker one is '
                           'eliminated unless the -both option is entered. '
                           'The default is 0.9. A value less than 1 is '
                           'helpful for picking both beads in a pair.')
        form.addParallelSection(threads=1, mpi=0)

    # -------------------------- INSERT steps functions -----------------------
    def _insertAllSteps(self):
        allOutputId = []
        self._initialize()
        self._prepareFailedForRetry()
        for tsId in self.tomoDict.keys():
            pickId = self._insertFunctionStep(self.pickGoldBeadsStep,
                                              tsId,
                                              prerequisites=[])
            outputID = self._insertFunctionStep(self.createOutputStep,
                                                tsId,
                                                prerequisites=pickId)
            allOutputId.append(outputID)

        self._insertFunctionStep(self.closeOutputSetsStep,
                                 OUTPUT_COORDINATES_3D_NAME,
                                 prerequisites=allOutputId)

    # --------------------------- STEPS functions -----------------------------
    def _initialize(self):
        self.tomoDict = {tomo.getTsId(): tomo.clone() for tomo in self.getInputTomoSet()}

    def pickGoldBeadsStep(self, tsId):
        """ Returns its result file only when beads were found: Continue picks again in the others. """
        try:
            logger.info(cyanStr(f'tsId = {tsId} -> Finding the gold beads...'))
            self.genTsPaths(tsId)
            tomo = self.tomoDict[tsId]

            # Run findbeads3d
            paramsFindbeads3d = {
                "-InputFile": tomo.getFileName(),
                "-OutputFile": self.getExtraOutFile(tsId, ext=MOD_EXT),
                "-BeadSize": self.beadDiameter.get(),
                "-MinRelativeStrength": self.minRelativeStrength.get(),
                "-MinSpacing": self.minSpacing.get(),
                "-StorageThreshold": 0.0
            }

            if self.beadsColor.get() == 1:
                paramsFindbeads3d["-LightBeads"] = ""

            self.runProgram(FINDBEADS3D_PROGRAM, paramsFindbeads3d)

            # Run model2point
            paramsModel2Point = {
                "-InputFile": self.getExtraOutFile(tsId, ext=MOD_EXT),
                "-OutputFile": self.getExtraOutFile(tsId, ext=XYZ_EXT),
            }
            self.runProgram(MODEL2POINT_PROGRAM, paramsModel2Point)

            if not self.formatGoldBead3DCoordinatesList(self.getExtraOutFile(tsId, ext=XYZ_EXT)):
                self.failedItems.append(tsId)
                logger.warning(yellowStr(f'tsId = {tsId} -> {FINDBEADS3D_PROGRAM} found no gold beads. '
                                         f'Check the fiducials diameter and the bead contrast. It is '
                                         f'left out and picked again on Continue.'))
                return None
            return self._stepResultFile('pick_%s' % tsId)

        except Exception as e:
            self.failedItems.append(tsId)
            logger.error(redStr(f'tsId = {tsId} -> {FINDBEADS3D_PROGRAM} or {MODEL2POINT_PROGRAM} execution '
                                f'failed with the exception -> {e}'))
            logger.error(traceback.format_exc())

    def createOutputStep(self, tsId):
        """ Returns its result file only when the beads were published: Continue retries the others. """
        tomo = self.tomoDict[tsId]
        if tsId in self.failedItems:
            self.addToOutFailedSet(tomo)
            return None
        coordFilePath = self.getExtraOutFile(tsId, ext=XYZ_EXT)
        try:
            coordList = self.formatGoldBead3DCoordinatesList(coordFilePath) if exists(coordFilePath) else []
            if not coordList:
                raise Exception(f'Output file {coordFilePath} was not generated or has no beads')
            self._publishCoordinates(tomo, coordList)
        except Exception as e:
            logger.error(redStr(f'tsId = {tsId} -> Unable to register the output with exception {e}. '
                                f'It is left out and picked again on Continue.'))
            logger.error(traceback.format_exc())
            self.addToOutFailedSet(tomo)
            return None
        return self._stepResultFile('output_%s' % tsId)

    @retry_on_sqlite_lock(log=logger)
    def _publishCoordinates(self, tomo, coordList: List[List[float]]) -> None:
        with self._lock:
            output = self.getOutputSetOfCoordinates3Ds(self.getInputTomoSet(pointer=True))
            output.setBoxSize(self.beadDiameter.get())

            for element in coordList:
                newCoord3D = Coordinate3D()
                newCoord3D.setVolume(tomo)
                newCoord3D.setX(element[0], constants.BOTTOM_LEFT_CORNER)
                newCoord3D.setY(element[1], constants.BOTTOM_LEFT_CORNER)
                newCoord3D.setZ(element[2], constants.BOTTOM_LEFT_CORNER)

                output.append(newCoord3D)
                output.update(newCoord3D)

            # Data persistence
            output.write()
            self._store(output)

    def closeOutputSetsStep(self, attrib):
        super().closeOutputSetsStep(attrib)
        return self._stepResultFile('close')

    # --------------------------- INFO functions ------------------------------
    def _summary(self):
        summary = []

        coords3D = getattr(self, OUTPUT_COORDINATES_3D_NAME, None)
        if coords3D is not None:
            summary.append(f"Input tomograms: {self.getInputTomoSet().getSize()}\n"
                           "Output coordinates 3D: "
                           f"{coords3D.getSize()}")
        return summary

    # --------------------------- UTILS functions -----------------------------
    def _stepResultPath(self, name: str) -> str:
        return self._getExtraPath(STEP_RESULTS_DIR, '%s.TXT' % name)

    def _stepResultFile(self, name: str) -> str:
        """ The result file of a step: Continue runs the step again once it is removed. """
        makePath(self._getExtraPath(STEP_RESULTS_DIR))
        path = self._stepResultPath(name)
        open(path, 'a').close()
        return path

    def _publishedTsIds(self) -> set:
        coords3D = getattr(self, OUTPUT_COORDINATES_3D_NAME, None)
        return set(coords3D.getUniqueValues(Coordinate3D.TOMO_ID_ATTR)) if coords3D else set()

    def _prepareFailedForRetry(self) -> None:
        """ Have Continue pick again in the tomograms that failed (or whose beads were never published).

        pyworkflow does not run a finished step again, so their steps, and the closing one, lose their
        result files. The failed output is dropped and made again with whatever fails this time. """
        self._dropFailedOutputs()
        publishedTsIds = self._publishedTsIds()
        retried = [tsId for tsId in self.tomoDict if tsId not in publishedTsIds]
        for tsId in retried:
            cleanPath(self._stepResultPath('pick_%s' % tsId), self._stepResultPath('output_%s' % tsId))
        if retried:
            cleanPath(self._stepResultPath('close'))

    def getOutputSetOfCoordinates3Ds(self,
                                     inTomosSetPointer: Pointer) -> SetOfCoordinates3D:
        coords3D = getattr(self, OUTPUT_COORDINATES_3D_NAME, None)
        if coords3D is not None:
            coords3D.enableAppend()
        else:
            inTomoSet = inTomosSetPointer.get()
            coords3D = self._createSetOfCoordinates3D(volSet=inTomoSet,
                                                      suffix='Fiducials3D')
            coords3D.setSamplingRate(inTomoSet.getSamplingRate())
            coords3D.setPrecedents(inTomoSet)
            coords3D.setStreamState(Set.STREAM_OPEN)

            self._defineOutputs(**{OUTPUT_COORDINATES_3D_NAME: coords3D})
            self._defineSourceRelation(inTomosSetPointer, coords3D)

        return coords3D

    @staticmethod
    def formatGoldBead3DCoordinatesList(coordFilePath: str) -> List[List[float]]:
        """This method takes the IMOD-based gold bead 3D
        coordinates obtained with find3dbeads program file
        path and returns a list containing each coordinate
        for each bead belonging to the tilt-series"""

        coorList = []

        with open(coordFilePath) as f:
            coorText = f.read().splitlines()

            for line in coorText:
                vector = line.split()
                if not vector:
                    continue
                coorList.append([float(vector[0]), float(vector[1]), float(vector[2])])

        return coorList



