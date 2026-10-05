function factors=upstreamContrastFactors(basis,h)
%UPSTREAMCONTRASTFACTORS Exact stable modulation factors at h=gOpto1*etaNorm.
% Pointwise modulation = -g*A(h)-h*B(h), no subtraction of condition means.
validateattributes(h,{'numeric'},{'scalar','finite','nonnegative'});
netA=zeros(1,4); netB=netA; targetA=netA; opponentA=netA;
targetB=netA; opponentB=netA;
for v=1:2
    X=basis.X{v}; V=basis.V{v};
    for t=1:2
        D=basis.D{t}; Q=basis.Q{t}; G=basis.G; P=h*Q;
        denominator=V+P+G;
        A=D.*V./(denominator.*(P+G));
        B=X.*Q./((V+G).*denominator);
        j=(v-1)*2+t;
        netA(j)=mean(A(:)); netB(j)=mean(B(:));
        channel=basis.TargetIndices(t); other=basis.TargetIndices(3-t);
        values=A(:,:,:,channel); targetA(j)=mean(values(:));
        values=A(:,:,:,other); opponentA(j)=mean(values(:));
        values=B(:,:,:,channel); targetB(j)=mean(values(:));
        values=B(:,:,:,other); opponentB(j)=mean(values(:));
    end
end
factors=struct('NetA',netA,'NetB',netB,'SignedA',targetA-opponentA, ...
    'SignedB',targetB-opponentB,'TargetA',targetA,'OpponentA',opponentA, ...
    'TargetB',targetB,'OpponentB',opponentB,'Product',h);
end
