% Independent appendix transcription for the reference values in tests/tyre.rs.
% Run: octave --quiet tests/reference/treadsim_cases.m
addpath(fileparts(mfilename('fullpath'))); format long g;
cases=[0 30*tan(pi/90) 0 0 0 0 0 0; -3 0 0 0 0 0 0 0; -2.4 30*tan(pi/60) 0.012 -0.36 0.015 0.012 0.25 0.003; 0.6 -30*tan(pi/36) -0.01 0.4 -0.01 -0.015 0.1 -0.002];
for i=1:rows(cases)
 c=cases(i,:);[fx,fy,mz,mzp]=treadsim_oracle(3000,.1,2.25e6,1,.03,30,c(1),c(2),c(5),c(3),c(4),c(6),c(7),c(8),30);
 fprintf('case %d: %.14f %.14f %.14f %.14f\n',i,fx,fy,mz,mzp);
end
