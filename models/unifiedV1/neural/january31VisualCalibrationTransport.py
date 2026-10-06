"""January 31 visual-only provenance gate. No response projection until its chain passes.
This review stops at C: the saved R2 grid is not bound to a specific green image.
Reads only named products. Never registers images, fits, or chooses conventions.
"""
import csv, gc, hashlib, json, struct, zlib
from pathlib import Path
import numpy as np
from januaryNativeOptoDecomposition import element, matrix, load_v5, trial_lists, hash_file, integer_vector
from januarySavedArchive import Archive, chars

REPO = Path(r'\\172.17.49.6\data\users\PK\colStimPipeline')
DATA = Path(r'\\172.17.49.6\data\Chip\Chip20240131')
SUMMARY = Path(r'\\172.17.49.6\data\Chip\Meta\summary\statisticsL-full43.mat')
HDF = r'C:\Program Files\MATLAB\R2023b\bin\win64\hdf5.dll'
PREVIOUS = REPO/'outputs/unifiedV1Phase/held-out-calibration-transport'
OUT = REPO/'outputs/unifiedV1Phase/jan31-visual-calibration-transport'
CODE = REPO/'models/unifiedV1/neural'
EXTERNAL = Path(r'\\172.17.49.6\data\users\PK\GeneralDataAnalyses\Current')
A = 0.00021244563475114026
B = 0.028151331512432903


def read_csv(path):
    with Path(path).open(encoding='utf-8-sig', newline='') as f:
        return list(csv.DictReader(f))


def write_csv(path, rows):
    with Path(path).open('w', encoding='utf-8', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)


def write_json(path, value):
    Path(path).write_text(json.dumps(value, indent=2, allow_nan=False)+'\n', encoding='utf-8')


def array_hash(value):
    a = np.ascontiguousarray(value)
    return hashlib.sha256(str(a.shape).encode()+str(a.dtype).encode()+a.tobytes()).hexdigest()


def validate_affine(t):
    t = np.asarray(t, dtype=float)
    if t.shape != (3,3) or not np.isfinite(t).all() or not np.array_equal(t[:,2], [0,0,1]) or abs(np.linalg.det(t)) < 1e-12:
        raise ValueError('Require a finite nonsingular MATLAB row-vector affine matrix')
    return t


def read_saved_affine(path):
    """Narrow Level-5 MCOS decoder; find typed numeric property, not byte patterns.
    The second top-level matrix is MATLAB's unnamed uint8 serialization workspace.
    Its MCOS object explicitly names affine2d and TransformationMatrix. Recurse
    nested miMatrix elements and require exactly one numeric 3x3 property.
    No source/target image binding is inferred from that property.
    """
    data = Path(path).read_bytes()
    if data[126:128] != b'IM' or b'MATLAB 5.0' not in data[:100]:
        raise ValueError('Expected little-endian Level-5 saved affine object')
    p = 128; streams = []
    while p < len(data):
        kind, value, p = element(data,p)
        if kind == 15:
            kind, value, _ = element(zlib.decompress(value),0)
        if kind != 14: raise ValueError('Unexpected top-level element')
        streams.append(value)
    if len(streams) != 2 or b'affine2d' not in streams[0]:
        raise ValueError('Expected one affine2d object and serialization workspace')
    name, workspace = matrix(streams[1])
    if name or workspace.dtype != np.uint8: raise ValueError('Invalid serialization workspace')
    workspace = workspace.ravel(order='F').tobytes()
    if workspace[2:4] != b'IM' or b'TransformationMatrix' not in workspace:
        raise ValueError('Missing typed TransformationMatrix property')
    candidates = []
    def visit(payload):
        if not payload: return
        kind, flags, pos = element(payload,0)
        if kind != 6 or len(flags) != 8: raise ValueError('Invalid matrix flags')
        cls = struct.unpack_from('<I',flags)[0] & 255
        if cls in range(4,16) and cls != 5:
            _, a = matrix(payload)
            if isinstance(a,np.ndarray) and a.shape == (3,3): candidates.append(a)
            return
        while pos < len(payload):
            kind, value, pos = element(payload,pos)
            if kind == 14: visit(value)
    kind, payload, _ = element(workspace,8)
    if kind != 14: raise ValueError('Invalid workspace root')
    visit(payload)
    if len(candidates) != 1: raise ValueError('Ambiguous 3x3 affine property')
    return validate_affine(candidates[0])


def read_green(path):
    data = Path(path).read_bytes()
    offset = struct.unpack_from('<I',data,10)[0]
    width, height = struct.unpack_from('<ii',data,18)
    bits = struct.unpack_from('<H',data,28)[0]
    compression = struct.unpack_from('<I',data,30)[0]
    if width != 512 or abs(height) != 512 or bits != 8 or compression != 0:
        raise ValueError('Unexpected saved green geometry/storage')
    palette = np.frombuffer(data[54:offset],np.uint8).reshape(-1,4)
    if len(palette) != 256 or not np.array_equal(palette[:,0],palette[:,1]) or not np.array_equal(palette[:,0],palette[:,2]):
        raise ValueError('Require saved grayscale BMP palette')
    a = np.frombuffer(data,np.uint8,offset=offset).reshape(abs(height),(width+3)//4*4)[:,:width]
    if height > 0: a = a[::-1]
    return palette[a,0].astype(float)


def rank_average(a):
    a = np.asarray(a); order = np.argsort(a,kind='stable'); ranks = np.empty(len(a)); i = 0
    while i < len(a):
        j = i+1
        while j < len(a) and a[order[j]] == a[order[i]]: j += 1
        ranks[order[i:j]] = (i+j-1)/2+1; i = j
    return ranks


def metrics(rows):
    y = np.array([float(q['Empirical']) for q in rows])
    p = np.array([float(q['CalibratedFrozenPrediction']) for q in rows]); r = y-p
    return dict(N=len(y), Pearson=float(np.corrcoef(y,p)[0,1]),
        Spearman=float(np.corrcoef(rank_average(y),rank_average(p))[0,1]),
        RMSE=float(np.sqrt(np.mean(r*r))), MAE=float(np.mean(abs(r))),
        SignAgreement=float(np.mean(np.sign(y)==np.sign(p))), ResidualMean=float(np.mean(r)),
        Intercept=A, Slope=B)


def require_coordinate_chain(audit):
    required = ('R2SessionGreenBinding','ReferenceToR2TransformBinding','GreenToNativeGridBinding')
    missing = [k for k in required if not audit['CoordinateLinks'][k]['Supported']]
    if missing: raise ValueError('PROVENANCE INSUFFICIENT: '+', '.join(missing))


def green_field_names(value, prefix=''):
    """Inspect stored keys/strings only; do not interpret arrays as text."""
    found = []
    if isinstance(value,dict):
        for k,v in value.items():
            name = prefix+'/'+k
            if 'green' in k.lower(): found.append(name)
            found += green_field_names(v,name)
    elif isinstance(value,list):
        for i,v in enumerate(value): found += green_field_names(v,prefix+'/'+str(i))
    elif isinstance(value,str) and ('green' in value.lower() or '_binned.bmp' in value.lower()):
        found.append(prefix+': '+value)
    return found


def run():
    OUT.mkdir(parents=True,exist_ok=True)
    ts_path = DATA/'run2/M28D20240131R2TS.mat'
    native_path = DATA/'run2/M28D20240131R2StabIntgS004E010.mat'
    ori_path = DATA/'run0/M28D20240131R0OrientationP2.mat'
    camera_path = DATA/'run2/Data_vdaqlog.mat'
    stab_path = DATA/'run2/M28D20240131R2StabCfg.mat'
    tf_path = DATA/'transformParams.mat'
    green_paths = [DATA/'green_binned.bmp',DATA/'green2_binned.bmp']
    ts = load_v5(ts_path,{'TS'})['TS']; header = ts['Header']; cond = header['Conditions']
    raw = load_v5(native_path,{'DataTrial','iFramesIntg','iFramesAnch','iFramesNmlTrial','DAVersion'})
    assert np.array_equal(integer_vector(raw['iFramesIntg']),np.arange(4,11))
    assert np.array_equal(integer_vector(raw['iFramesAnch']),[1,2,3])
    assert np.array_equal(integer_vector(raw['iFramesNmlTrial']),[1,2,3])
    maps = raw.pop('DataTrial'); assert maps.shape == (512,512,110)
    slices,original = trial_lists(ts,maps.shape[2]); assert np.isfinite(maps).all()
    geometry = list(maps.shape); del maps; gc.collect()
    records = []
    for c in range(1,12):
        records.append(dict(RunID='20240131R2',SavedConditionIndex=c,
            TypeCond=int(np.asarray(cond['TypeCond']).ravel()[c-1]),
            VisualOrientation=int(np.asarray(cond['GaborOrt']).ravel()[c-1]),
            Contrast=float(np.asarray(cond['StimCon']).ravel()[c-1]),
            GaborSF=float(np.asarray(cond['GaborSF']).ravel()[c-1]),
            GaborPhase=float(np.asarray(cond['GaborPhase']).ravel()[c-1]),
            ProjectorImage=cond['ProjImg'][c-1],TrialCount=len(slices[c])))
    assert [q['Contrast'] for q in records] == [0,0,8,11,15,40,0,8,11,15,40]
    assert [q['VisualOrientation'] for q in records] == [0]*6+[90]*5
    assert records[0]['TypeCond']==0 and all(q['TypeCond']==3 for q in records[1:])
    assert all(q['ProjectorImage'].endswith('Dot0125P00000L000HTInf.bmp') for q in records[1:])
    assert int(header['ExptInfo']['NumRun'].item()) == 2
    write_csv(OUT/'jan31Conditions.csv',records)
    identity = [dict(Condition=c,DataTrialSlice=int(s),OriginalTSTrial=int(t))
        for c in slices for s,t in zip(slices[c],original[c])]
    write_csv(OUT/'jan31SavedValidTrialIdentity.csv',identity)
    ori = load_v5(ori_path,{'Mask','RespCondPCA','Ort','Crop','SizePxl'})
    assert ori['RespCondPCA'].shape==(512,512,12) and ori['Mask'].shape==(512,512)
    labels = integer_vector(ori['Ort']); assert np.array_equal(labels,np.arange(0,180,15))
    assert np.array_equal(integer_vector(ori['Crop']),[1,1,512,512])
    weight = ori['RespCondPCA'][:,:,6]-ori['RespCondPCA'][:,:,0]
    assert np.isfinite(weight).all() and np.sum(abs(weight[ori['Mask']])) > 0
    with Archive(SUMMARY,HDF) as f:
        entries = []
        for entry in (115,116,117):
            row = dict(Entry=entry)
            for k in ('monkey','date','run','greenImgID','referenceBlockNo','alignmentBlockNo','baselineTS'):
                a = f.reference('/datastruct/'+k,entry-1)
                row[k] = chars(a) if k in ('monkey','date','run','baselineTS') and a.dtype==np.uint16 else a.tolist()
            entries.append(row)
        block_entries = integer_vector(f.get('/analysisBlockID'))
        assert block_entries[37]==116 and block_entries[38]==117
        masks = f.get('/imagingData/mask')
        mask_equal = [bool(np.array_equal(ori['Mask'],masks[:,:,i])) for i in (37,38)]
        assert all(mask_equal)
        ds_fields = f.names('/datastruct')
        r2_entries = []
        # This is the saved experiment-list index, not a network discovery crawl.
        for e in range(len(f.get('/datastruct/date'))):
            if chars(f.reference('/datastruct/date',e))=='20240131' and chars(f.reference('/datastruct/run',e))=='2':
                r2_entries.append(e+1)
    assert not r2_entries
    camera = load_v5(camera_path,{'VDaqSettings','MsgLog','savename'})
    camera_green = green_field_names(camera)
    ts_green = green_field_names(header)
    assert not ts_green
    preview_files = camera['VDaqSettings']['refimg']['filename']
    assert len(preview_files)==1 and '20240126' in preview_files[0] and preview_files[0].endswith('green_binned.bmp')
    assert len(camera_green)==1
    # VDaq.callbackUpdateRefImage uses this for GUI CData only; never as a frame warp.
    t = read_saved_affine(tf_path)
    g0,g2 = [read_green(p) for p in green_paths]
    corr = float(np.corrcoef(g0.ravel(),g2.ravel())[0,1])
    gradient = float(np.corrcoef(np.concatenate([v.ravel() for v in np.gradient(g0)]),
        np.concatenate([v.ravel() for v in np.gradient(g2)]))[0,1])
    calibration = json.loads((PREVIOUS/'calibrationProvenance.json').read_text())
    assert calibration['Intercept']==A and calibration['Slope']==B
    sources = [ts_path,native_path,ori_path,camera_path,stab_path,tf_path,*green_paths,SUMMARY,
        PREVIOUS/'baselineFrozenTransport.csv',PREVIOUS/'calibrationProvenance.json',
        REPO/'exptListBiasingFullChip.m',REPO/'utils/generateFilenames.m',REPO/'utils/loadBehavImagingData.m',
        REPO/'utils/loadGreenImg.m',REPO/'coregisterGreenImages.m',CODE/'buildOrientationOpponentMap.m',
        CODE/'projectNeuralConditions.m',CODE/'extractJanuaryBaseline.m',CODE/'registerNeuralReference.m',
        REPO/'utils/getUsableTrials.m',EXTERNAL/'gaStabIntegrate.m',
        EXTERNAL/'Tools/+WideField/+app/@VDaq/VDaq.m',EXTERNAL/'Tools/+WideField/+app/@VDaq/saveTrial.m',
        EXTERNAL/'Tools/+WideField/+app/@VDaq/plotsPreview.m']
    audit = dict(RunID='20240131R2',Decision='C. PROVENANCE INSUFFICIENT',
        NativeGeometry=geometry,OriginalTSTrials=len(ts['Trial']['Items']),PhysicalSlices=110,
        SavedValidTrials=110,ConditionTrialCounts=[len(slices[c]) for c in slices],
        SavedValidIdentityPassed=True,ValiditySource='iValidBLKCond / iValidBLKTrialCond; never Outcome',
        SavedFramesIntegration=integer_vector(raw['iFramesIntg']).tolist(),
        SavedFramesAnchor=integer_vector(raw['iFramesAnch']).tolist(),
        SavedFramesNormalization=integer_vector(raw['iFramesNmlTrial']).tolist(),
        FrameRate=float(header['Imaging']['FrameRate'].item()),
        FrameDurationMS=float(header['Imaging']['FrameDuration'].item()),
        Timing='Authoritative frames4:10; nominal200-500ms relative to fixation/trial reference. Task onset150ms; intended+50ms latency. Imaging-trigger/behavior clock offset unresolved; legacy-20ms display offset irrelevant.',
        IntegrationFormula='(mean(frames4:10)-mean(frames1:3))/mean(frames1:3)',
        DAVersion=raw['DAVersion']['String'],StandaloneR2ExperimentEntries=r2_entries,
        BaselineLinkedFromSummaryBlocks=[38,39],SavedEntries=entries,
        BaselineGreenMetadataFields=[k for k in ds_fields if 'baseline' in k.lower() and 'green' in k.lower()],
        R2HeaderGreenReferences=ts_green,R2CameraLogGreenReferences=camera_green,
        R2CameraPreviewReferenceFiles=preview_files,
        CameraPreviewReferenceRole='VDaq.callbackLoadRefImage / callbackUpdateRefImage: GUI reference CData; saveTrial bins camera data without applying refimg. Not an acquisition-grid registration.',
        R2LogFirst=header['MsgLog'][0],R2LogLast=header['MsgLog'][-1],
        OrientationSource=str(ori_path),OrientationLabels=labels.tolist(),ZeroIndex=1,NinetyIndex=7,
        SignConvention='saved RespCondPCA(:,:,7)-RespCondPCA(:,:,1); positive means90',
        ReferenceWeightSHA256=array_hash(weight),ReferenceMaskSHA256=array_hash(ori['Mask']),
        ReferenceMaskPixels=int(ori['Mask'].sum()),SavedSummaryMasksEqualReference=mask_equal,
        Crop=integer_vector(ori['Crop']).tolist(),SizePxlMM=float(ori['SizePxl'].item()),
        SavedTransformPath=str(tf_path),SavedTransformMatrix=t.tolist(),
        SavedTransformIsIdentity=bool(np.array_equal(t,np.eye(3))),
        ForwardInverseSame=bool(np.array_equal(t,np.linalg.inv(t))),
        TransformFileHasSourceTargetImageNames=False,
        ProducerTransformDirection='reference green (moving) -> current/session green (fixed); MATLAB row vectors',
        DateLevelTransformCaveat='generateFilenames names one transformParams.mat per date; current opto green2 metadata does not bind it to baseline R2.',
        GreenQC=dict(Paths=[str(p) for p in green_paths],PixelsIdentical=bool(np.array_equal(g0,g2)),
            RawPixelPearson=corr,GradientPearson=gradient,
            Meaning='Descriptive image comparison only; no acceptance threshold, registration optimization or convention selection. Correlation cannot supply missing acquisition provenance.'),
        CoordinateLinks=dict(
            R2SessionGreenBinding=dict(Supported=False,Evidence='R2 TS/header/log names no session green. VDaqSettings.refimg names Jan26 green but producer uses it for GUI display only. No standalone R2 experiment entry; opto entries only baselineTS=2.'),
            ReferenceToR2TransformBinding=dict(Supported=False,Evidence='Existing Jan31 identity affine has no source/target image names. Opto green2 is known; its applicability to R2 is not established.'),
            GreenToNativeGridBinding=dict(Supported=False,Evidence='Full512 geometry and saved-valid trials pass, but same dimensions do not establish which green-camera reference applies. No refcfg/dx/dy reused as a green transform.')),
        Intercept=A,Slope=B,CalibrationChanged=False,UpstreamChanged=False,DecoderChanged=False,
        Jan26TransformReused=False,NewRegistrationEstimated=False,EmpiricalProjectionComputed=False,
        Jan31FrozenForwardComputed=False,PostHocAffineFit=False,OptoNeuralDataUsed=False,
        SourcesSHA256={str(p):hash_file(p) for p in sources})
    try: require_coordinate_chain(audit)
    except ValueError as exc: audit['GateFailure']=str(exc)
    else: raise RuntimeError('This bounded review must stop unless the missing provenance is independently resolved')
    write_json(OUT/'jan31ProvenanceAudit.json',audit)
    checks = [
        ('Saved-valid slice/TS identity','PASS','110/110; 10 percondition;144originalTS trials'),
        ('Window and geometry','PASS','512x512x110;frames4:10;anchor/normalization1:3;20Hz'),
        ('Reference and label sign','PASS','Jan31R0OrientationP2;Ort0=index1;Ort90=index7;response90-response0'),
        ('Reference SNR ROI','PASS','88413pixels;exactmatchsummaryblocks38/39;nativecrop1:512'),
        ('Actual visual conditions','PASS','blank +V0/V90 at0/8/11/15/40%;no patterned opto; no interpolation'),
        ('Transform direction','NOT RESOLVED FOR R2','producer reference->session;Jan31T=identity so inversion changes nothing;Jan26Tnever reused'),
        ('Reference green','PARTIAL','entry115 ->Jan31green_binned;R2camera preview ->Jan26green_binned;preview is GUI-only, not a supported alternative map'),
        ('Session green/native-grid link','BLOCKED','R4/R5green2 is explicit;R2sessiongreenunspecified;camera preview namesJan26green but does not register frames'),
        ('Sign reversal /0-90 inversion','NOT PERFORMED','No documented plausible alternative; no signed transport residual computed'),
        ('Geometry versus registration','PARTIAL','No crop mismatch observed; equal geometry does not prove registration'),
        ('Alternative convention selection','NOT PERFORMED','No best-correlation selection or new registration'),
    ]
    write_csv(OUT/'jan31CoordinateSanityChecks.csv',[dict(Check=k,Status=s,Evidence=e) for k,s,e in checks])
    prior = read_csv(PREVIOUS/'baselineFrozenTransport.csv'); comparison = []; residuals = []
    for cluster,label in [(1,'Original calibration: Jan26R2 /Cluster1'),(2,'Previous donor transport: Jan26R2 /Cluster2')]:
        rr = [q for q in prior if int(q['ModelPowerCluster'])==cluster]
        comparison.append(dict(Dataset=label,RunID='20240126R2',ModelPowerCluster=cluster,
            Status='accepted saved rows; original in-sample' if cluster==1 else 'accepted saved rows; same R2 new donor',
            Evaluated=True,AvailableConditions=11,**metrics(rr)))
        for q in rr:
            residuals.append(dict(Dataset=label,RunID='20240126R2',ModelPowerCluster=cluster,
                SavedConditionIndex=q['SavedConditionIndex'],VisualOrientation=q['VisualOrientation'],Contrast=q['Contrast'],
                TrialCount=12,Empirical=q['Empirical'],ModelRaw=q['ModelRaw'],
                CalibratedFrozenPrediction=q['CalibratedFrozenPrediction'],
                ResidualEmpiricalMinusPrediction=q['ResidualEmpiricalMinusPrediction'],Status='accepted saved result'))
    nan = float('nan')
    comparison.append(dict(Dataset='Independent session: Jan31R2 /Cluster2',RunID='20240131R2',ModelPowerCluster=2,
        Status='C. PROVENANCE INSUFFICIENT; not evaluated',Evaluated=False,AvailableConditions=11,
        N=0,Pearson=nan,Spearman=nan,RMSE=nan,MAE=nan,SignAgreement=nan,ResidualMean=nan,Intercept=A,Slope=B))
    for q in records:
        residuals.append(dict(Dataset='Independent session: Jan31R2 /Cluster2',RunID='20240131R2',ModelPowerCluster=2,
            SavedConditionIndex=q['SavedConditionIndex'],VisualOrientation=q['VisualOrientation'],Contrast=q['Contrast'],
            TrialCount=q['TrialCount'],Empirical=nan,ModelRaw=nan,CalibratedFrozenPrediction=nan,
            ResidualEmpiricalMinusPrediction=nan,Status='not computed: coordinate gate failed'))
    write_csv(OUT/'visualCalibrationTransport.csv',comparison)
    write_csv(OUT/'visualCalibrationConditionResiduals.csv',residuals)
    write_json(OUT/'decision.json',dict(Decision='C. PROVENANCE INSUFFICIENT',
        Reason=audit['GateFailure'],CalibrationTransportConclusion='not determined',
        NextEvidenceRequired='Independent acquisition-era binding of Jan31R2 to its green/camera coordinate frame, with the existing reference-to-that-grid mapping or documented unchanged reference grid. Do not estimate a new registration.',
        NewPhaseUncommitted=True,NewFits=0,NewRegistration=0,UpstreamChanges=0,DecoderChanges=0))
    print(json.dumps(dict(Decision=audit['Decision'],TrialCounts=audit['ConditionTrialCounts'],
        SavedTransform=t.tolist(),PriorMetrics=comparison[:2]),indent=2))

if __name__=='__main__': run()