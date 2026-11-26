# cmsRun runTauParTv3_cfg.py inputFiles=file:miniaod.root maxEvents=100 models=TauParTv3_DM_L2,TauParTv3_DM_L2_tautoken storeDebug=1
# Works on Run 2 and Run 3 MiniAOD; no conditions needed.
import FWCore.ParameterSet.Config as cms
from FWCore.ParameterSet.VarParsing import VarParsing

from TauParT.Producers.tauParTv3_cff import DEFAULT_MODELS, addTauParTv3

options = VarParsing('analysis')
options.register('models', ','.join(DEFAULT_MODELS), VarParsing.multiplicity.singleton, VarParsing.varType.string,
                 'comma-separated model names; userFloats are <model>:*')
options.register('storeDebug', False, VarParsing.multiplicity.singleton, VarParsing.varType.bool,
                 'store raw records, inputs and outputs (test/validate_encoder.py)')
options.register('threads', 1, VarParsing.multiplicity.singleton, VarParsing.varType.int, 'threads')
options.setDefault('outputFile', 'tauParTv3.root')
options.parseArguments()

process = cms.Process('TAUPART')
process.load('FWCore.MessageService.MessageLogger_cfi')
process.MessageLogger.cerr.FwkReport.reportEvery = 100
process.options.numberOfThreads = options.threads
process.maxEvents.input = options.maxEvents
process.source = cms.Source('PoolSource', fileNames=cms.untracked.vstring(options.inputFiles))

addTauParTv3(process, models=options.models.split(','), label='slimmedTausTauParTv3', storeDebug=options.storeDebug)
process.p = cms.Path(process.slimmedTausTauParTv3)

process.out = cms.OutputModule('PoolOutputModule',
    fileName=cms.untracked.string(options.outputFile),
    outputCommands=cms.untracked.vstring('drop *', 'keep *_slimmedTausTauParTv3_*_*'),
)
process.e = cms.EndPath(process.out)
