function demo_bonus(device)
% Opt-in hardware demo. Never route the microphone back to the loudspeaker.
folder=fileparts(mfilename('fullpath'));
out=fullfile(folder,'local');
if isfile(fullfile(out,'capture.mat')) || isfile(fullfile(out,'live.mat'))
    error('Archive the old local folder before starting a new demonstration.');
end
assert(exist('audioPlayerRecorder','class')==8 || exist('audioPlayerRecorder','file')~=0, ...
    'Audio Toolbox and a supported full duplex device are required.');
disp('Recording one open-loop 16 s trial. Keep the room quiet.');
live_bonus(device,'capture');
r=load(fullfile(out,'capture.mat'));
result=room_test(r.x,r.d,r.fs,out,'Laptop',NaN);
fprintf('Bulk delay = %d samples. Speech ERLE = %.2f dB.\n',result.bulk,result.erle);
disp('Starting the 10 ms frame trial. Keep the hardware and levels unchanged.');
live_bonus(device,'live');
end
