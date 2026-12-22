function [e,history]=cancel_frame(x,d,h,history)
buf=[history;x]; y=filter(h,1,buf);
e=d-y(numel(history)+1:end);
history=buf(end-numel(h)+2:end);
end
