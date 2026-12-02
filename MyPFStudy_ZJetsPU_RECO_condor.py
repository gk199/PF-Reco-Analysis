# RECO for the Z+jets PU study: HLT:Fake2,RAW2DIGI,L1Reco,RECO -> AODSIM.
# Modified for condor submission with VarParsing, same pattern as
# MyPFStudy_ReReco_RAW2DIGI_L1Reco_RECO_phaseScan_condor.py.
#
# HLT:Fake2 is required — this sample's generation (GEN,SIM,DIGI,L1,DIGI2RAW)
# never ran an HLT step, so TriggerResults::HLT doesn't exist; the standard
# NanoAOD sequence downstream needs it to exist (doesn't need a real trigger
# decision). Fake2 is the standard pass-through menu for exactly this case.
#
# Usage:
#   cmsRun MyPFStudy_ZJetsPU_RECO_condor.py \
#       inputFiles=root://path/to/ZJetsPU_GEN-SIM-RAW_1.root \
#       outputFile=ZJetsPU_nominal_AOD_1.root \
#       maxEvents=-1
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing

options = VarParsing('analysis')
options.inputFiles = 'file:input.root'
options.outputFile = 'ZJetsPU_AOD.root'
options.parseArguments()

from Configuration.Eras.Era_Run3_2025_cff import Run3_2025

process = cms.Process('HLT', Run3_2025)

process.load('Configuration.StandardSequences.Services_cff')
process.load('SimGeneral.HepPDTESSource.pythiapdt_cfi')
process.load('FWCore.MessageService.MessageLogger_cfi')
process.load('Configuration.EventContent.EventContent_cff')
process.load('SimGeneral.MixingModule.mixNoPU_cfi')
process.load('Configuration.StandardSequences.GeometryRecoDB_cff')
process.load('Configuration.StandardSequences.MagneticField_cff')
process.load('HLTrigger.Configuration.HLT_Fake2_cff')
process.load('Configuration.StandardSequences.RawToDigi_cff')
process.load('Configuration.StandardSequences.L1Reco_cff')
process.load('Configuration.StandardSequences.Reconstruction_cff')
process.load('Configuration.StandardSequences.EndOfProcess_cff')
process.load('Configuration.StandardSequences.FrontierConditions_GlobalTag_cff')

process.maxEvents = cms.untracked.PSet(
    input = cms.untracked.int32(options.maxEvents),
    output = cms.optional.untracked.allowed(cms.int32, cms.PSet)
)

process.source = cms.Source('PoolSource',
    fileNames = cms.untracked.vstring(options.inputFiles),
    secondaryFileNames = cms.untracked.vstring()
)

process.options = cms.untracked.PSet(
    numberOfThreads = cms.untracked.uint32(1),
    numberOfStreams = cms.untracked.uint32(0),
    wantSummary = cms.untracked.bool(False),
    deleteNonConsumedUnscheduledModules = cms.untracked.bool(True),
)

from Configuration.AlCa.GlobalTag import GlobalTag
process.GlobalTag = GlobalTag(process.GlobalTag, 'auto:phase1_2025_realistic', '')

process.AODSIMoutput = cms.OutputModule('PoolOutputModule',
    compressionAlgorithm = cms.untracked.string('LZMA'),
    compressionLevel = cms.untracked.int32(4),
    dataset = cms.untracked.PSet(
        dataTier = cms.untracked.string('AODSIM'),
        filterName = cms.untracked.string('')
    ),
    eventAutoFlushCompressedSize = cms.untracked.int32(31457280),
    fileName = cms.untracked.string('file:' + options.outputFile),
    outputCommands = process.AODSIMEventContent.outputCommands,
    overrideInputFileSplitLevels = cms.untracked.bool(True)
)

process.raw2digi_step      = cms.Path(process.RawToDigi)
process.L1Reco_step        = cms.Path(process.L1Reco)
process.reconstruction_step = cms.Path(process.reconstruction)
process.endjob_step        = cms.EndPath(process.endOfProcess)
process.AODSIMoutput_step  = cms.EndPath(process.AODSIMoutput)

# process.schedule imported from cff in HLTrigger.Configuration (HLT:Fake2 path)
process.schedule.extend([
    process.raw2digi_step,
    process.L1Reco_step,
    process.reconstruction_step,
    process.endjob_step,
    process.AODSIMoutput_step,
])
from PhysicsTools.PatAlgos.tools.helpers import associatePatAlgosToolsTask
associatePatAlgosToolsTask(process)

from HLTrigger.Configuration.customizeHLTforMC import customizeHLTforMC
process = customizeHLTforMC(process)

from FWCore.Modules.logErrorHarvester_cff import customiseLogErrorHarvesterUsingOutputCommands
process = customiseLogErrorHarvesterUsingOutputCommands(process)

from Configuration.StandardSequences.earlyDeleteSettings_cff import customiseEarlyDelete
process = customiseEarlyDelete(process)
