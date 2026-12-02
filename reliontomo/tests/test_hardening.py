# **************************************************************************
# *
# * Regression tests for reliontomo outputs that came out wrong without saying so:
# * particles paired with another particle's coordinate, dropped rows, broken command lines,
# * gain and defects never applied, a Continue that crashed and an ignored particle subset.
# * They need no Relion binaries nor datasets.
# *
# **************************************************************************
import unittest

from emtable import Table
from pyworkflow.tests import BaseTest

from tomo.constants import SCIPION, BOTTOM_LEFT_CORNER
from reliontomo.constants import (RLN_TOMONAME, RLN_IMAGENAME, SCIPION_COORD_X, SCIPION_COORD_Y, SCIPION_COORD_Z,
                                  SCIPION_COORD_GROUP_ID)
from reliontomo.convert import convert50_tomo

# Where a bottom-left coordinate is, against the Scipion one, in these fake coordinates
BOTTOM_LEFT_OFFSET = 1000.0


class FakeCoordinate:
    def __init__(self, objId, tomoId, x, y, z):
        self.objId, self.tomoId, self.pos = objId, tomoId, (x, y, z)
        self.linked = False

    def getObjId(self):
        return self.objId

    def getTomoId(self):
        return self.tomoId

    def _get(self, axis, convention):
        if convention == BOTTOM_LEFT_CORNER and not self.linked:
            raise Exception("3D coordinate must be referred to a volume to get its origin.")
        value = self.pos[axis]
        return value + BOTTOM_LEFT_OFFSET if convention == BOTTOM_LEFT_CORNER else value

    def getX(self, convention=SCIPION):
        return self._get(0, convention)

    def getY(self, convention=SCIPION):
        return self._get(1, convention)

    def getZ(self, convention=SCIPION):
        return self._get(2, convention)


class FakeCoordinates(list):
    """A SetOfCoordinates3D as Scipion iterates it: in id order, handing over one same object for every row, linked
    to its tomogram only by iterCoordinates (a bottom-left position needs the tomogram)."""

    def iterCoordinates(self, volume=None, orderBy='id'):
        reused = FakeCoordinate(None, None, 0, 0, 0)
        for coord in sorted(list.__iter__(self), key=lambda item: item.getObjId()):
            reused.objId, reused.tomoId, reused.pos = coord.objId, coord.tomoId, coord.pos
            reused.linked = True
            yield reused

    def iterItems(self, **kwargs):
        raise AssertionError("iterItems hands coordinates over without their tomogram: use iterCoordinates")

    def __iter__(self):
        return self.iterCoordinates()


class FakeParticles:
    def __init__(self, coordinates):
        self.coordinates, self.items, self.nReParticles = coordinates, [], None

    def getSamplingRate(self):
        return 1.0

    def getCoordinates3D(self):
        return self.coordinates

    def append(self, item):
        self.items.append(item.clone())

    def setNReParticles(self, n):
        self.nReParticles = n


def particlesStar(rows, withScipionCoords=True):
    """The particles star Relion gives back: one row per (tomoName, x, y, z) of the coordinate that produced it."""
    columns = [RLN_TOMONAME, RLN_IMAGENAME]
    if withScipionCoords:
        columns += [SCIPION_COORD_X, SCIPION_COORD_Y, SCIPION_COORD_Z, SCIPION_COORD_GROUP_ID]
    table = Table(columns=columns)
    for index, (tomoName, x, y, z) in enumerate(rows, start=1):
        values = [tomoName, 'Subtomograms/%s/%d_data.mrcs' % (tomoName, index)]
        if withScipionCoords:
            values += [x, y, z, 1]
        table.addRow(*values)
    return table


def convertParticles(table, coordinates, calculateWarpCoords=True):
    particles = FakeParticles(coordinates)
    convert50_tomo.Reader('particles.star', table).starFile2PseudoSubtomograms(
        particles, calculateWarpCoords=calculateWarpCoords, coordFactor=2)
    return particles


class TestParticlesFromStar(BaseTest):
    """1: every particle Relion gives back is read, each with the coordinate that produced it."""

    def setUp(self):
        # Ids interleave the two tomograms, as a picking over both at once leaves them
        self.coordinates = FakeCoordinates([FakeCoordinate(1, 'TS_02', 10, 11, 12),
                                            FakeCoordinate(2, 'TS_01', 20, 21, 22),
                                            FakeCoordinate(3, 'TS_02', 30, 31, 32)])
        # The star is written tomogram by tomogram: TS_01 first, then TS_02
        self.rows = [('TS_01', 20, 21, 22), ('TS_02', 10, 11, 12), ('TS_02', 30, 31, 32)]

    def assertWarpCoordinatesOfTheirOwnCoordinate(self, particles):
        for item, (tomoName, x, y, z) in zip(particles.items, self.rows):
            self.assertEqual(item.getTsId(), tomoName)
            expected = [2 * (value + BOTTOM_LEFT_OFFSET) for value in (x, y, z)]
            self.assertEqual([item.getCoordX(), item.getCoordY(), item.getCoordZ()], expected,
                             "A particle got the Warp coordinates of another coordinate")

    def testEachParticleGetsTheWarpCoordinatesOfItsOwnCoordinate(self):
        particles = convertParticles(particlesStar(self.rows), self.coordinates)

        self.assertEqual(len(particles.items), 3)
        self.assertWarpCoordinatesOfTheirOwnCoordinate(particles)

    def testAStarWithoutScipionCoordinatesPairsTomogramByTomogram(self):
        particles = convertParticles(particlesStar(self.rows, withScipionCoords=False), self.coordinates)

        self.assertWarpCoordinatesOfTheirOwnCoordinate(particles)

    def testAParticleWithoutItsCoordinateFailsInsteadOfTakingAnother(self):
        rows = self.rows + [('TS_01', 99, 99, 99)]

        with self.assertRaisesRegex(RuntimeError, 'TS_01'):
            convertParticles(particlesStar(rows), self.coordinates)

    def testEveryRowIsReadWhenNoCoordinateIsNeeded(self):
        # More particles than coordinates: rows are what Relion gave back, and none is dropped
        rows = self.rows + [('TS_01', 99, 99, 99)]

        particles = convertParticles(particlesStar(rows), self.coordinates, calculateWarpCoords=False)

        self.assertEqual(len(particles.items), 4)
        self.assertEqual(particles.nReParticles, 4)


class TestParticlesFromStarWithStoredSets(BaseTest):
    """1, end to end with real Sets: the star coords2Star writes for the extraction, read back as Relion returns it."""

    @classmethod
    def setUpClass(cls):
        from pyworkflow.tests import setupTestProject
        setupTestProject(cls)

    def testEachParticleGetsTheWarpCoordinatesOfItsOwnStoredCoordinate(self):
        import os
        from os.path import join
        import mrcfile
        import numpy as np
        from pwem.protocols import EMProtocol
        from pyworkflow.object import Pointer
        from tomo.objects import SetOfTomograms, Tomogram, SetOfCoordinates3D, Coordinate3D
        from reliontomo.constants import IN_PARTICLES_STAR, PARTICLES_TABLE

        dataDir = self.getOutputPath('stored')
        os.makedirs(dataDir, exist_ok=True)

        def newSetFile(name):
            fileName = join(dataDir, '%s.sqlite' % name)
            if os.path.exists(fileName):
                os.remove(fileName)
            return fileName

        def publish(outputSet):
            producer = self.proj.newProtocol(EMProtocol)
            self.proj.saveProtocol(producer)
            producer._defineOutputs(outputSet=outputSet)
            producer._store()
            return Pointer(producer, extended='outputSet').get()

        tomos = SetOfTomograms(filename=newSetFile('tomograms'))
        tomos.setSamplingRate(1.0)
        for tsId in ('TS_01', 'TS_02'):
            tomoFn = join(dataDir, '%s.mrc' % tsId)
            with mrcfile.new(tomoFn, overwrite=True) as mrc:
                mrc.set_data(np.zeros((16, 16, 16), dtype=np.float32))
            tomo = Tomogram(location=tomoFn)
            tomo.setTsId(tsId)
            tomo.setSamplingRate(1.0)
            tomos.append(tomo)
        tomos.write()
        tomos = publish(tomos)
        tomoDict = {tomo.getTsId(): tomo.clone() for tomo in tomos}

        coords = SetOfCoordinates3D(filename=newSetFile('coordinates'))
        coords.setSamplingRate(1.0)
        coords.setBoxSize(4)
        coords.setPrecedents(tomos)
        # Ids interleave the tomograms; the star is written tomogram by tomogram
        bottomLeft = [('TS_02', (1, 2, 3)), ('TS_01', (4, 5, 6)), ('TS_02', (7, 8, 9))]
        for tsId, position in bottomLeft:
            coord = Coordinate3D()
            coord.setVolume(tomoDict[tsId])
            coord.setPosition(*position, BOTTOM_LEFT_CORNER)
            coords.append(coord)
        coords.write()
        coords = publish(coords)

        convert50_tomo.Writer.coords2Star(coords, tomoDict, dataDir)
        starFile = join(dataDir, IN_PARTICLES_STAR)
        particles = FakeParticles(coords)
        convert50_tomo.Reader(starFile, Table(fileName=starFile, tableName=PARTICLES_TABLE)) \
            .starFile2PseudoSubtomograms(particles, calculateWarpCoords=True, coordFactor=2)

        got = sorted((item.getTsId(), (item.getCoordX(), item.getCoordY(), item.getCoordZ()))
                     for item in particles.items)
        expected = sorted((tsId, tuple(2.0 * value for value in position)) for tsId, position in bottomLeft)
        self.assertEqual(got, expected, "A particle got the Warp coordinates of another coordinate")


class TestRelion4Path(BaseTest):
    """2: the RELION 4 conversion and validation can be reached at all."""

    def testTheRelion4ReaderTakesTheArgumentsItIsAlwaysGiven(self):
        from reliontomo.convert import convert40_tomo

        particles = FakeParticles(FakeCoordinates([]))
        # readSetOfPseudoSubtomograms gives every reader these arguments; an empty star reads nothing
        convert40_tomo.Reader('particles.star', Table(columns=[RLN_TOMONAME])).starFile2PseudoSubtomograms(
            particles, calculateWarpCoords=False, coordFactor=1)

        self.assertEqual(particles.items, [])

    def testTheRelion4WriterWritesTheRelionNameOfEachParticle(self):
        import os
        import tempfile
        from pyworkflow.object import String
        from relion.convert import OpticsGroups
        from reliontomo.convert import convert40_tomo
        from reliontomo.objects import RelionPSubtomogram

        particle = RelionPSubtomogram(fileName='Subtomograms/TS_01/1_data.mrc', samplingRate=1.0, tsId='TS_01',
                                      relionParticleName='TS_01/1', opticsGroupId=1, classId=1, rdnSubset=1,
                                      x=10, y=11, z=12, manifoldIndex=1)
        particle.setObjId(1)
        import numpy as np
        from pwem.objects import Transform
        particle.setTransform(Transform(matrix=np.eye(4)))

        class Acquisition:
            opticsGroupInfo = String(OpticsGroups.create().toString())

        class OneParticle:
            def getSamplingRate(self):
                return 1.0

            def getFirstItem(self):
                return particle

            def getAcquisition(self):
                return Acquisition()

            def iterSubtomos(self):
                return iter([particle])

        outStar = os.path.join(tempfile.mkdtemp(), 'particles.star')
        convert40_tomo.Writer().pseudoSubtomograms2Star(OneParticle(), outStar)

        with open(outStar) as f:
            self.assertIn('TS_01/1', f.read())

    def testRefinementValidatesWithoutTheResizeOptionOfRelion5(self):
        from unittest import mock
        from reliontomo.protocols import protocol_base_refine

        # Without RELION 5 the protocol has no doResizeRef: the reference must just match the particles
        prot = object.__new__(protocol_base_refine.ProtRelionRefineBase)
        particles = mock.MagicMock()
        particles.getSamplingRate.return_value = 1.0
        particles.are2dStacks.return_value = False
        particles.getBoxSize.return_value = 64
        particles.getDimensions.return_value = (64, 64, 64)
        reference = mock.MagicMock()
        reference.getSamplingRate.return_value = 2.0
        reference.getDimensions.return_value = (64, 64, 64)
        attributes = {'getInputParticles': lambda: particles,
                      'referenceVolume': mock.MagicMock(get=lambda: reference),
                      'solventMask': mock.MagicMock(get=lambda: None),
                      'numberOfMpi': mock.MagicMock(get=lambda: 3),
                      'gpusToUse': mock.MagicMock(get=lambda: '0')}
        for name, value in attributes.items():
            object.__setattr__(prot, name, value)

        with mock.patch.object(protocol_base_refine, 'IS_RELION_50', False), \
                mock.patch.object(protocol_base_refine.ProtRelionTomoBase, '_validate', return_value=[]):
            errors = protocol_base_refine.ProtRelionRefineBase._validate(prot)

        self.assertTrue(any('same sampling rate' in error for error in errors), errors)


def protocolWith(protocolClass, **values):
    """A protocol of protocolClass whose params give ``values`` (``get()``) or are the objects given."""
    from unittest import mock

    prot = object.__new__(protocolClass)
    for name, value in values.items():
        object.__setattr__(prot, name, value if callable(value) else mock.MagicMock(get=mock.MagicMock(return_value=value)))
    return prot


def options(cmd):
    """The options of a command line, each with its value: a glued option shows up as one wrong token."""
    return cmd.split()


class TestCommandLines(BaseTest):
    """3: the command lines Relion is given are well formed."""

    def testTomogramReconstructionAsksForOddAndEvenTomogramsWithItsRealOption(self):
        from reliontomo.protocols.protocol_re5_rec_tomogram import ProtRelion5TomoReconstruct, SINGLE_TOMO

        prot = protocolWith(ProtRelion5TomoReconstruct, unbinnedWidth=4096, unbinnedHeight=4096,
                            unbinnedThickness=2000, binnedPixSize=10.0, binThreads=4, genEvenOddTomos=True,
                            recTomoMode=SINGLE_TOMO + 1, doCtfCorrection=False,
                            _getExtraPath=lambda *parts: '/'.join(('extra',) + parts))

        self.assertIn('--generate_split_tomograms', options(prot.genTomoRecCmd()))
        self.assertNotIn('----generate_split_tomograms', prot.genTomoRecCmd())

    def testPostProcessingKeepsTheMtfPixelSizeApartFromTheNextOption(self):
        from unittest import mock
        from reliontomo.protocols.protocol_post_process import ProtRelionPostProcess

        volume = mock.MagicMock()
        volume.getHalfMaps.return_value = 'half1.mrc,half2.mrc'
        mask = mock.MagicMock()
        mask.getFileName.return_value = 'mask.mrc'
        prot = protocolWith(ProtRelionPostProcess, calPixSize=1.5, inVolume=mock.MagicMock(get=lambda: volume),
                            solventMask=mock.MagicMock(get=lambda: mask), mtf='mtf.star', origDetectorPixSize=0.83,
                            estimateBFactor=True, lowestResBFit=10.0, useOwnBFactor=False, skipFscWeight=False,
                            _getExtraPath=lambda *parts: '/'.join(('extra',) + parts),
                            _genExtraParamsCmd=lambda: '')

        cmd = options(prot.genPostProcessCmd())

        self.assertEqual(cmd[cmd.index('--mtf_angpix') + 1], '0.83')
        self.assertIn('--auto_bfac', cmd)

class TestMotionCorrectionCorrections(BaseTest):
    """4: motion correction gives Relion the gain of the movies and the defects file, as absolute paths."""

    def _motionCorrection(self, gain, defects):
        from unittest import mock
        from reliontomo.protocols.protocol_motion_corr import ProtRelionTomoMotionCorr

        movies = mock.MagicMock()
        movies.getGain.return_value = gain
        prot = protocolWith(ProtRelionTomoMotionCorr, inputTiltSeriesM=mock.MagicMock(get=lambda: movies),
                            defectFile=defects, binThreads=4, outputInFloat16=False, saveEvenOdd=False,
                            saveSumPowerSpectra=False, bFactor=150, patchX=5, patchY=5, groupFrames=1,
                            binningFactor=1, gainRot=0, gainFlip=0, eerFractionation=32, _genExtraParamsCmd=lambda: '',
                            _getExtraPath=lambda *parts: '/'.join(('extra',) + parts))
        # What a new instance had before (the constructor is skipped here)
        for name in ('gainFn', 'defectsFn'):
            object.__setattr__(prot, name, None)
        return prot

    def testTheGainAndTheDefectsReachRelionAlsoWhenAContinueStartsAtTheCorrection(self):
        import os

        # Built without convertInputStep having run in this process, as a Continue from the correction does
        cmd = options(self._motionCorrection('Runs/000002_Import/extra/gain.mrc', 'defects.txt')
                      .getMotionCorrSubtomosCmd())

        self.assertEqual(cmd[cmd.index('--gainref') + 1], os.path.abspath('Runs/000002_Import/extra/gain.mrc'))
        self.assertEqual(cmd[cmd.index('--defect_file') + 1], os.path.abspath('defects.txt'))
        self.assertIn('--gain_rot', cmd)

    def testWithoutGainNorDefectsNoneIsAskedFor(self):
        cmd = options(self._motionCorrection(None, None).getMotionCorrSubtomosCmd())

        self.assertNotIn('--gainref', cmd)
        self.assertNotIn('--defect_file', cmd)


class TestImportSubtomogramsContinue(BaseTest):
    """5: importing subtomograms continues, with its folder already made."""

    def testTheSubtomogramsFolderOfAnEarlierRunDoesNotStopTheImport(self):
        import os
        import tempfile
        from unittest import mock
        from reliontomo.protocols import protocol_import_subtomograms_from_star as module

        extra = tempfile.mkdtemp()
        prot = protocolWith(module.ProtImportSubtomogramsFromStar,
                            _getExtraPath=lambda *parts: os.path.join(extra, *parts))
        os.makedirs(os.path.join(extra, module.SUBTOMOGRAMS_DIR))  # Made by the run that is continued

        with mock.patch.object(module.ProtBaseImportFromStar, '_initialize', return_value=None):
            prot._initialize()

        self.assertTrue(os.path.isdir(os.path.join(extra, module.SUBTOMOGRAMS_DIR)))


class TestPerParticlePerTiltSubset(BaseTest):
    """6: the per particle per tilt refinements work on the particles they are given, a subset included."""

    def testTheParticlesRelionRefinesAreTheOnesOfTheInputSet(self):
        from unittest import mock
        from reliontomo.protocols.protocol_base_per_part_per_tilt import ProtRelionPerParticlePerTiltBase

        particles = mock.MagicMock()
        particles.getParticlesStar.return_value = 'Runs/000010_Extract/extra/particles.star'  # Every particle
        particles.getTomogramsStar.return_value = 'tomograms.star'
        particles.getTrajectoriesStar.return_value = None
        volume = mock.MagicMock()
        volume.getHalfMaps.return_value = 'half1.mrc,half2.mrc'
        mask = mock.MagicMock()
        mask.getFileName.return_value = 'mask.mrc'
        prot = protocolWith(ProtRelionPerParticlePerTiltBase, inReParticles=mock.MagicMock(get=lambda: particles),
                            recVolume=mock.MagicMock(get=lambda: volume), inRefMask=mock.MagicMock(get=lambda: mask),
                            boxSize=128, binThreads=4, _getPostProcessStar=lambda: None, _genExtraParamsCmd=lambda: '',
                            _getExtraPath=lambda *parts: '/'.join(('Runs/000020_CtfRefine/extra',) + parts))

        cmd = options(prot._genIOCommand())

        from reliontomo.constants import IN_PARTICLES_STAR
        self.assertEqual(cmd[cmd.index('--p') + 1], 'Runs/000020_CtfRefine/extra/' + IN_PARTICLES_STAR)


class TestInputCoordinatesSubclass(BaseTest):
    """Coordinates given as a subclass of SetOfCoordinates3D, as a Set stored in a database is, are coordinates."""

    def testExtractionFromStoredCoordinatesValidates(self):
        from tomo.objects import SetOfCoordinates3D
        from reliontomo.protocols.protocol_base_relion import ProtRelionTomoBase

        class StoredCoordinates(SetOfCoordinates3D):
            pass

        coordinates = StoredCoordinates()
        prot = protocolWith(ProtRelionTomoBase, getInputParticles=lambda: coordinates)

        self.assertTrue(prot.isInputSetOf3dCoords())
        # Coordinates have no Relion particles flag to check: validating them must not ask for it
        self.assertEqual(ProtRelionTomoBase._validate(prot), [])



class TestReconstructionMemory(BaseTest):
    """A particle reconstruction keeps to a memory limit from its first run, instead of retrying with a fixed one."""

    def _reconstruction(self, memoryLimit, numberOfMpi=3):
        from unittest import mock
        from reliontomo.protocols.protocol_re5_reconstruc_particle_from_ts import ProtRelion5ReconstructParticle

        return protocolWith(ProtRelion5ReconstructParticle, memoryLimit=memoryLimit, numberOfMpi=numberOfMpi,
                            symmetry='O', binThreads=3, snrWiener=0,
                            _genCommonExtractAndRecCmd=lambda: '--p in.star --o extra',
                            _genRecParticleCmd=mock.MagicMock(return_value='--p in.star --mem 8.0'))

    def _memOption(self, prot):
        from reliontomo.protocols.protocol_re5_reconstruc_particle_from_ts import ProtRelion5ReconstructParticle

        cmd = options(ProtRelion5ReconstructParticle._genRecParticleCmd(prot))
        return float(cmd[cmd.index('--mem') + 1])

    def testBothReconstructionsOfferTheLimitAndLeaveItAutomaticByDefault(self):
        from reliontomo.protocols.protocol_re5_reconstruc_particle_from_ts import ProtRelion5ReconstructParticle
        from reliontomo.protocols.protocol_reconstruc_particle_from_ts import ProtRelionReconstructParticle

        for protocolClass in (ProtRelion5ReconstructParticle, ProtRelionReconstructParticle):
            self.assertEqual(protocolClass().memoryLimit.get(), 0)

    def testTheLimitOfTheFormIsGivenToRelion(self):
        self.assertEqual(self._memOption(self._reconstruction(memoryLimit=8)), 8.0)

    def testTheRelion4ReconstructionAlsoKeepsToTheLimit(self):
        from reliontomo.protocols.protocol_reconstruc_particle_from_ts import ProtRelionReconstructParticle

        prot = protocolWith(ProtRelionReconstructParticle, memoryLimit=8, numberOfMpi=3, symmetry='O', binThreads=3,
                            snrWiener=0, _genCommonCmd=lambda: '--p in.star ', _getExtraPath=lambda: 'extra')

        cmd = options(prot._genRecParticleCmd())
        self.assertEqual(cmd[cmd.index('--mem') + 1], '8.0')

    def testWithoutALimitEachMpiGetsAShareOfTheFreeMemory(self):
        from unittest import mock
        from reliontomo.protocols import protocol_base_relion

        free = mock.MagicMock(available=30 * 1024 ** 3)
        with mock.patch.object(protocol_base_relion.psutil, 'virtual_memory', return_value=free):
            memory = self._memOption(self._reconstruction(memoryLimit=0, numberOfMpi=3))

        self.assertAlmostEqual(memory, protocol_base_relion.AUTO_MEMORY_FRACTION * 10, places=1)

    def testAFailedReconstructionIsNotRunAgain(self):
        from unittest import mock
        from reliontomo import Plugin
        from reliontomo.protocols.protocol_re5_reconstruc_particle_from_ts import ProtRelion5ReconstructParticle

        prot = self._reconstruction(memoryLimit=8)
        with mock.patch.object(Plugin, 'runRelionTomo', side_effect=RuntimeError('killed')) as run:
            with self.assertRaises(RuntimeError):
                ProtRelion5ReconstructParticle.relionReconstructParticle(prot)

        self.assertEqual(run.call_count, 1)


if __name__ == '__main__':
    unittest.main()
