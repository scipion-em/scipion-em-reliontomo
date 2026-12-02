# *
# * Authors:     Scipion Team
# *
# * Unidad de  Bioinformatica of Centro Nacional de Biotecnologia , CSIC
# *
# * This program is free software; you can redistribute it and/or modify
# * it under the terms of the GNU General Public License as published by
# * the Free Software Foundation; either version 2 of the License, or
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
# *  e-mail address 'scipion-users@lists.sourceforge.net'
# *
# **************************************************************************
from os.path import exists, join
from typing import Union

from emtable import Table

from pwem.objects import Volume, FSC
from pwem.protocols import EMProtocol
from pyworkflow import BETA, PROD
from pyworkflow.object import Pointer
import psutil

from pyworkflow.protocol import PointerParam, StringParam, IntParam, FloatParam
from pyworkflow.utils import Message, createLink
from reliontomo import Plugin
from reliontomo.constants import IN_PARTICLES_STAR, POSTPROCESS_DIR, OPTIMISATION_SET_STAR, PSUBTOMOS_SQLITE, \
    OUT_PARTICLES_STAR, OUT_TOMOS_STAR, TRAJECTORIES_STAR
from reliontomo.convert import writeSetOfPseudoSubtomograms, readSetOfPseudoSubtomograms, convert50_tomo
from reliontomo.objects import RelionSetOfPseudoSubtomograms
from tomo.objects import SetOfCoordinates3D

IS_RELION_50 = Plugin.isRe50()
# Share of the free memory an automatic memory limit leaves to Relion, keeping a safety margin
AUTO_MEMORY_FRACTION = 0.85


class ProtRelionTomoBase(EMProtocol):
    _devStatus = BETA if IS_RELION_50 else PROD

    def __init__(self, **kwargs):
        super().__init__(**kwargs)

    @staticmethod
    def _defineCommonInputParams(form):
        form.addSection(label=Message.LABEL_INPUT)
        form.addParam('inReParticles', PointerParam,
                      important=True,
                      strict=True,
                      pointerClass='RelionSetOfPseudoSubtomograms',
                      label='Pseudo-Subtomograms',
                      help='Pseudo-subtomograms do not aim to accurately represent the scattering potential of '
                           'the underlying particles. Instead, they serve as a practical means to implement an '
                           'approximation to the 2D approach within the existing RELION framework. In the original '
                           'RELION4 article an accurate defition is given, see:\n '
                           'https://doi.org/10.7554/eLife.83724\n '
                           'A more technical explanation, pseudo-subtomograms are 3D-Arrays (volumes) that '
                           'constructed from the sums of 2D tilt-series images pre-multiplied by contrast transfer '
                           'functions (CTFs), along with auxiliary arrays that store the corresponding sum of squared '
                           'CTFs and the frequency of observation for each 3D voxel.')

    @staticmethod
    def _insertBinThreadsParam(form):
        form.addParam('binThreads', IntParam,
                      label='Relion threads',
                      important=True,
                      default=3,
                      help='Number of threads used by Relion each time it is called in the protocol execution. For '
                           'example, if 2 Scipion threads and 3 Relion threads are set, the tilt-series, tomograms, etc '
                           'will be processed in groups of 2 at the same time with a call of tomo3d with 3 threads '
                           'each, so 6 threads will be used at the same time. Beware the memory of your machine has '
                           'memory enough to load together the number of tilt-series, tomograms, etc specified by '
                           'Scipion threads.')

    @staticmethod
    def _insertMemoryLimitParam(form):
        form.addParam('memoryLimit', FloatParam,
                      label='Memory limit per MPI (GB)',
                      default=0,
                      help='Approximate maximum memory, in GB, each MPI process may use for the reconstruction. Relion '
                           'reduces the threads that compute partial reconstructions in parallel to keep below it. '
                           'With 0 it is set at launch time to %d%% of the free memory of the machine divided by the '
                           'number of MPI. Beware each MPI process also loads its own copy of the data, so on a single '
                           'machine fewer MPI and more Relion threads use less memory.' % (AUTO_MEMORY_FRACTION * 100))

    @staticmethod
    def _defineExtraParams(form, addAdditionalSection=True):
        if addAdditionalSection:
            form.addSection(label='Additional')
        form.addParam('extraParams', StringParam,
                      label='Additional arguments',
                      help="In this box command-line arguments may be provided that are not generated by the GUI. This "
                           "may be useful for testing developmental options and/or expert use of the program, e.g: \n"
                           "--verb 1\n"
                           "--pad 2\n")

    # --------------------------- UTILS functions -----------------------------
    def getInputParticles(self, returnPointer: bool = False) -> Union[
        Pointer, RelionSetOfPseudoSubtomograms, SetOfCoordinates3D]:
        reParticlesPointer = self.inReParticles
        return reParticlesPointer if returnPointer else reParticlesPointer.get()

    def _genMemoryLimitCmd(self):
        """The --mem option: the limit given in the form or, with none, a share of the free memory per MPI."""
        memoryLimit = self.memoryLimit.get()
        if not memoryLimit or memoryLimit <= 0:
            freeGb = psutil.virtual_memory().available / 1024 ** 3
            memoryLimit = AUTO_MEMORY_FRACTION * freeGb / max(self.numberOfMpi.get(), 1)
        return '--mem %.1f' % max(memoryLimit, 1.0)

    def getOutStarFileName(self):
        return self._getExtraPath(IN_PARTICLES_STAR)

    def genInStarFile(self, withPriors=False, are2dParticles=False):
        """It will check if the set size and the stored particles star file are of the same size or not. In
        the first case, a link will be made to the previous particles star file to avoid generating it and in the
        second case, a new file will be generated containing only the ones present in the input set.
        :param withPriors: Applies only if using Relion 4. Consider the prior angles.
        :param are2dParticles: Applies only if using Relion 5. Used to choose the fields that will be present in
        the generated particles.star file, as they are not the same depending on if the particles are 2D or 3D.
        """
        inReParticlesSet = self.getInputParticles()
        outStarFileName = self.getOutStarFileName()
        # if IS_RELION_50:
        #     withPriors = False
        # if inReParticlesSet.getSize() == inReParticlesSet.getNReParticles() and not withPriors:
        #     if inReParticlesSet.getSize() == inReParticlesSet.getNReParticles():
        #         self.info("Using existing star (%s) file instead of generating a new one." %
        #                   inReParticlesSet.getParticlesStar())
        #         createLink(inReParticlesSet.getParticlesStar(), outStarFileName)
        # else:
        #     self.info("Less particles detected in the input set respecting to it associated star file. Assuming "
        #               "that a subset was made. Writing the new particles file.")
        if IS_RELION_50:
            outPath = self._getExtraPath()
            writer = convert50_tomo.Writer()
            writer.pseudoSubtomograms2Star(inReParticlesSet, outPath, are2dParticles=are2dParticles)
        else:
            writeSetOfPseudoSubtomograms(inReParticlesSet, outStarFileName, withPriors=withPriors)

    def _genPostProcessOutputMrcFile(self, fileName):
        """File generated using the sharpening protocol (called post-process protocol) and also using the
        rec particle from TS protocol in case the optional input 'solvent mask' is introduced."""
        postProccesMrc = Volume()
        postProccesMrc.setFileName(self._getExtraPath(POSTPROCESS_DIR, fileName))
        sRate = -1
        if getattr(self, 'inReParticles', None):
            sRate = self.inReParticles.get().getCurrentSamplingRate()
        elif getattr(self, 'inVolume', None):
            sRate = self.inVolume.get().getSamplingRate()
        postProccesMrc.setSamplingRate(sRate)

        return postProccesMrc

    def genRelionParticles(self,
                           optimisationFileName=OPTIMISATION_SET_STAR,
                           particles=OUT_PARTICLES_STAR,
                           tomograms=OUT_TOMOS_STAR,
                           trajectories=TRAJECTORIES_STAR,
                           binningFactor=None,
                           boxSize=None):
        """Generate a RelionSetOfPseudoSubtomograms object containing the files involved for the next protocol,
        considering that some protocols don't generate the optimisation_set.star file. In that case, the input Object
        which represents it will be copied and, after that, this method will be used to update the corresponding
        attribute."""

        # Create the set
        inParticlesSet = self.getInputParticles()
        psubtomoSet = RelionSetOfPseudoSubtomograms.create(self.getPath(), template=PSUBTOMOS_SQLITE)
        psubtomoSet.copyInfo(inParticlesSet)

        # Verify out star file
        optimSetStar = self._getExtraPath(optimisationFileName)
        if exists(optimSetStar):
            psubtomoSet.filesMaster = optimSetStar

        particles = self._getExtraPath(particles)
        if exists(particles):
            psubtomoSet.setParticles(particles)

        tomograms = self._getExtraPath(tomograms)
        if exists(tomograms):
            psubtomoSet.setTomogramsStar(tomograms)

        trajectiories = self._getExtraPath(trajectories)
        if exists(trajectiories):
            psubtomoSet.setTrajectoriesStar(trajectories)

        if binningFactor:
            psubtomoSet.setRelionBinning(binningFactor)

        # If not provided, the box size copied from the input particles is kept
        if boxSize:
            psubtomoSet.setBoxSize(boxSize)

        # Fill the items (pseudo subtomos/particles) from de particles star file
        psubtomoSet.setSamplingRate(psubtomoSet.getCurrentSamplingRate())
        readSetOfPseudoSubtomograms(psubtomoSet, isRelion5=IS_RELION_50)

        return psubtomoSet

    def genFSCs(self, starFile, tableName, fscColumns):
        fscSet = self._createSetOfFSCs()
        table = Table(fileName=starFile, tableName=tableName)
        resolution_inv = table.getColumnValues('rlnResolution')
        for columnName in fscColumns:
            columValues = table.getColumnValues(columnName)
            fsc = FSC(objLabel=columnName[3:])
            fsc.setData(resolution_inv, columValues)
            fscSet.append(fsc)

        fscSet.write()
        return fscSet

    def _genExtraParamsCmd(self):
        return ' ' + self.extraParams.get() if self.extraParams.get() else ''

    def isInputSetOf3dCoords(self):
        # isinstance, not the exact class: a Set may be a subclass of its native one (e.g. stored in a database)
        return isinstance(self.getInputParticles(), SetOfCoordinates3D)

    # -------------------------- INFO functions -------------------------------
    def _validate(self):
        errorMsg = []
        inParticles = self.getInputParticles()
        if not self.isInputSetOf3dCoords():
            areRe5Particles = inParticles.areRe5Particles()
            if IS_RELION_50 and not areRe5Particles:
                errorMsg.append('The introduced particles were not generated with Relion 5, while the plugin is '
                                'currently configured to work with Relion 5. Please consider:'
                                '\n - Calling the protocol "Extract subtomos" to convert the particles into Relion 5 '
                                'format OR'
                                '\n - Configuring the plugin to work with Relion 4.')
            if not IS_RELION_50 and areRe5Particles:
                errorMsg.append('The introduced particles were generated with Relion 5, while the plugin is currently '
                                'configured to work with Relion 4. Please consider configuring the plugin to work with '
                                'Relion 5.')
        return errorMsg
