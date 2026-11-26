# cmsDriver.py ... -s NANO --customise TauParT/Producers/tauParTv3_nano_cff.nanoAOD_addTauParTv3
# all six score sets of SCORES.md: --customise TauParT/Producers/tauParTv3_nano_cff.nanoAOD_addAllTauScores
import FWCore.ParameterSet.Config as cms
from PhysicsTools.NanoAOD.common_cff import Var

from TauParT.Producers.tauParTv3_cff import DEFAULT_MODELS, addTauParTv3, useLocalModels

DISCRIMINANTS = {'VSjet': 'tauvsjet', 'VSe': 'tauvse', 'VSmu': 'tauvsmu'}
_BACKGROUND = {'VSjet': 'jets', 'VSe': 'electrons', 'VSmu': 'muons'}
# HPS decay mode -> class tag of the DM models
DECAY_MODES = {0: '1h0p', 1: '1h1p', 2: '1h2p', 10: '3h0p', 11: '3h1p'}
_NOT_EVALUATED = ('not evaluated (|eta| >= 2.5, decay mode other than 0,1,5,6,10,11, or no '
                  'decayModeFindingNewDMs)')
_DEEPTAU_VSJET = "tauID('byVVVLooseDeepTau2018v2p5VSjet')"


def nanoColumn(model, suffix, prefix='raw'):
    """'TauParTv3_DM_L2', 'VSjet' -> 'rawTauParTv3DML2VSjet'"""
    return f"{prefix}{model.replace('_', '')}{suffix}"


def nanoAOD_addTauParTv3(process, models=DEFAULT_MODELS, precision=-1, minVSjet=None):
    module = addTauParTv3(process, models=models, taus=process.finalTaus.src.value(), label='slimmedTausTauParTv3')
    process.finalTaus.src = 'slimmedTausTauParTv3'
    process.tauTask.add(module)
    cut = process.finalTaus.cut.value()
    # no ID term in finalTaus.cut: every tau is kept already
    if 'tauID(' in cut:
        if cut.count(_DEEPTAU_VSJET) != 1:
            raise RuntimeError(f'nanoAOD_addTauParTv3: finalTaus.cut has no single {_DEEPTAU_VSJET} term: {cut}')
        if minVSjet is None:
            passing = ' || '.join(f"userInt('{model}:evaluated') > 0" for model in models)
        else:
            passing = ' || '.join(f"userFloat('{model}:tauvsjet') > {minVSjet}" for model in models)
        process.finalTaus.cut = cut.replace(_DEEPTAU_VSJET, f'{_DEEPTAU_VSJET} || {passing}')
    process.tauTable.doc = f'slimmedTaus after basic selection ({process.finalTaus.cut.value()})'
    variables = process.tauTable.variables
    for model in models:
        evaluated = f"userInt('{model}:evaluated') > 0"
        for suffix, name in DISCRIMINANTS.items():
            key = f'{model}:{name}'
            setattr(variables, nanoColumn(model, suffix),
                    Var(f"?hasUserFloat('{key}')?userFloat('{key}'):-1", float, precision=precision,
                        doc=f'{model} tau vs {_BACKGROUND[suffix]}, S/(S+B) of its softmax; -1 if {_NOT_EVALUATED}'))
        setattr(variables, nanoColumn(model, '', prefix='ptCorr'),
                Var(f"?{evaluated}?userFloat('{model}:ptCorr'):1", float, precision=precision,
                    doc=f'{model} pt correction, pt(gen vis)/pt(reco) from the regressed px and py ratios; trained on '
                        f'genuine taus, electrons and muons, not meaningful for jets; 1 if {_NOT_EVALUATED}'))
        if 'DM' not in model:
            continue
        setattr(variables, nanoColumn(model, '', prefix='decayMode'),
                Var(f"userInt('{model}:decayMode')", 'int16',
                    doc=f'{model} most probable decay mode (0, 1, 2, 10, 11); -1 if {_NOT_EVALUATED}'))
        # same convention as qConfPNet / qConfUParT
        plus = f"userFloat('{model}:taupvstaum')"
        setattr(variables, nanoColumn(model, '', prefix='qConf'),
                Var(f"?{evaluated} && {plus} >= 0?{plus} - 0.5:0", float, precision=precision,
                    doc=f'{model} signed charge confidence, P(tau+)/(P(tau+) + P(tau-)) - 0.5 over the tau classes; '
                        f'0 if {_NOT_EVALUATED}'))
        setattr(variables, nanoColumn(model, '', prefix='charge'),
                Var(f"userInt('{model}:charge')", 'int16',
                    doc=f'{model} predicted charge, the sign of qConf: +1 if P(tau+) > P(tau-), -1 if smaller; '
                        f'0 if {_NOT_EVALUATED}'))
        total = ' + '.join(f"userFloat('{model}:dm_prob_{tag}')" for tag in DECAY_MODES.values())
        for dm, tag in DECAY_MODES.items():
            setattr(variables, nanoColumn(model, '', prefix=f'probDM{dm}'),
                    Var(f"?{evaluated} && ({total}) > 0?userFloat('{model}:dm_prob_{tag}')/({total}):-1", float,
                        precision=precision,
                        doc=f'{model} normalised probability of decay mode {dm} ({tag}), both charges summed; '
                            f'-1 if {_NOT_EVALUATED}'))
    return process


def nanoAOD_addTauT(process):
    from Configuration.Eras.Modifier_run2_nanoAOD_106Xv2_cff import run2_nanoAOD_106Xv2
    from Configuration.Eras.Modifier_run3_nanoAOD_pre142X_cff import run3_nanoAOD_pre142X
    from PhysicsTools.NanoAOD.nano_cff import nanoAOD_addTauIds
    rerun = cms.PSet(taus=cms.bool(False))
    (run2_nanoAOD_106Xv2 | run3_nanoAOD_pre142X).toModify(rerun, taus=True)
    if rerun.taus.value():
        # nanoAOD_customizeCommon runs after this function and would replace the taus made here
        raise RuntimeError('nanoAOD_addTauT: this era re-runs tau IDs in nanoAOD_customizeCommon; add "tauT" there')
    nanoAOD_addTauIds(process, idsToRun=['tauT'])
    for suffix, bkg in (('VSjet', 'jet'), ('VSe', 'e'), ('VSmu', 'mu')):
        name = f'byTauT{suffix}raw'
        setattr(process.tauTable.variables, f'rawTauT{suffix}',
                Var(f"?isTauIDAvailable('{name}')?tauID('{name}'):-1", float, precision=10,
                    doc=f'TauT raw {suffix} discriminator p_tau/(p_tau+p_{bkg}), -1 if not an HPS tau'))
    return process


def nanoAOD_addAllTauScores(process):
    nanoAOD_addTauT(process)
    return nanoAOD_addTauParTv3(process)


def nanoAOD_addAllTauScoresGrid(process):
    nanoAOD_addAllTauScores(process)
    useLocalModels(process.slimmedTausTauParTv3)
    return process
