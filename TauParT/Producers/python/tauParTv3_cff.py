import os

import FWCore.ParameterSet.Config as cms

from TauParT.Producers.tauParTv3_cfi import tauParTv3 as _tauParTv3

_onnx_dir = '/eos/cms/store/group/phys_tau/fbilandz/TauParTv3/ONNXExport/TauParTv3'
MODELS = ('TauParTv3_DM_L2', 'TauParTv3_DM_L2_tautoken')
DEFAULT_MODELS = ('TauParTv3_DM_L2', 'TauParTv3_DM_L2_tautoken')
# where grid jobs put the model files, relative to their working directory (test/nano_Summer24/fetchModelsAndRun.sh)
GRID_MODEL_DIR = 'TauParTv3_models'


def modelPath(model):
    return f'{_onnx_dir}/{model}/{model}.onnx'


def modelPSet(model, prefix=None):
    if model not in MODELS:
        raise ValueError(f'{model}: not one of {MODELS}')
    return cms.PSet(modelPath=cms.string(modelPath(model)), jsonPath=cms.string(''),
                    prefix=cms.string(prefix or model))


# slimmedTaus with TauParTv3_DM_L2 and TauParTv3_DM_L2_tautoken scores. Same inputs for Run 2 and Run 3 MiniAOD.
slimmedTausTauParTv3 = _tauParTv3.clone(models=cms.VPSet(*[modelPSet(m) for m in DEFAULT_MODELS]))


def addTauParTv3(process, models=DEFAULT_MODELS, taus='slimmedTaus', label='slimmedTausTauParTv3', **kwargs):
    module = _tauParTv3.clone(taus=taus, models=cms.VPSet(*[modelPSet(m) for m in models]), **kwargs)
    setattr(process, label, module)
    return module


def useLocalModels(module, directory=GRID_MODEL_DIR):
    for pset in module.models:
        pset.modelPath = f'{directory}/{os.path.basename(pset.modelPath.value())}'
    return module
