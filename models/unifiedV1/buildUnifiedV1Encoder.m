function state = buildUnifiedV1Encoder(p)
if nargin==0, p = buildUnifiedV1Params(); end
state.params = p; state.visualOrientations = [0 90];
rf = makeV1RFs(p);
state.energy = cell(1,2); state.pool = cell(1,2); visual = cell(1,2);
for v = 1:2
    state.energy{v} = computeV1Energy(p,rf,state.visualOrientations(v),100);
    state.pool{v} = computeNormalization(state.energy{v},p);
    visual{v} = (state.energy{v}./(state.pool{v}+p.G50)).^p.PowerN;
end
state.decoders.names = {'columnar','feature'};
state.decoders.weights = {buildColumnarDecoder(p,visual),buildFeatureDecoder(visual)};
state.decoders.training = struct('orientations',[0 90],'contrast',100, ...
    'optoUsed',false,'behaviorUsed',false,'scale','mean signed visual DV at 100% = 1');
state.featureDimensions = p.featureDimensions;
end
