% Compare finite eight-channel designs with a shared input.
% Run from the MATLAB command window using reconstruction.
rng(538);
x = randn(1,128);
for design = [2 32 48; 0 .35 .10]
    L = design(1); beta = design(2);
    if L == 2
        h = [1 1]/sqrt(2);
    else
        t = (0:L-1)-(L-1)/2;
        h = sqrt(2)*(2*beta*cos((1+beta)*pi*t/2)+sin((1-beta)*pi*t/2)./t) ...
            ./ (pi*(1-4*beta^2*t.^2));
    end
    pair = [h; h.*(-1).^(0:L-1)];
    delay = 7*(L-1);
    y = zeros(1,numel(x)+2*delay);
    for k=0:7
        row = 1;
        for s=0:2
            impulse = zeros(1,(L-1)*2^s+1);
            impulse(1:2^s:end) = pair(1+bitget(k,3-s),:);
            row = conv(row,impulse);
        end
        w = conv(x,row);
        w(mod(0:numel(w)-1,8)~=0) = 0;
        y = y+conv(w,fliplr(row));
    end
    relative = norm(y(delay+(1:numel(x)))-x)/norm(x);
    fprintf('%d taps, delay %d samples, relative error %.6g%%\n',L,delay,100*relative);
end
