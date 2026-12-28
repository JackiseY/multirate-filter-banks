function xlabel_pi_fractions(varargin)
% xlabel_pi_fractions Labels the x axis at specific fraction multiples of pi
%
%   xlabel_pi_fractions(N)  sets the tick labels to be multiples of pi/N.
%   If not specified, N defaults to 4.
%
%   xlabel_pi_fractions(AX,...)  sets the tick labels for the axis with
%   handle AX.
%
%   NOTE: This function imbeds a callback function in the relavent axis
%   ruler object so that the tick labels are automatically updated for any
%   change in the axis limits. However, saving figures with axes that use
%   this function may result in an error when reopening the .fig figure
%   file later if this function is not found on the MATLAB path.
%
% See also ylabel_pi_fractions

% MIT License
% 
% Copyright (c) 2024 Michael Heinz
% 
% Permission is hereby granted, free of charge, to any person obtaining a copy
% of this software and associated documentation files (the "Software"), to deal
% in the Software without restriction, including without limitation the rights
% to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
% copies of the Software, and to permit persons to whom the Software is
% furnished to do so, subject to the following conditions:
% 
% The above copyright notice and this permission notice shall be included in all
% copies or substantial portions of the Software.
% 
% THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
% IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
% FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
% AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
% LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
% OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
% SOFTWARE.

[h, N] = processInputs(varargin{:});
newTicks = getNewTickValues(get(h,'XLim'), N);
labels = getNewTickLabelStrings(newTicks);

% Update axes object tick labels
set(h,'TickLabelInterpreter','latex');
set(h,'XTick', newTicks, 'XTickLabel',labels);

% Set axes ruler callback to automatically call this function again for any
% change to the axis limits.
ruler = get(h, 'XAxis');
ruler.LimitsChangedFcn = @(src,event) xlabel_pi_fractions(h, N);
end

function [h, N] = processInputs(varargin)
N = 4;
if nargin < 1
    h = gca;
else
    if ishandle(varargin{1})
        h = varargin{1};
        if nargin > 1
            N = varargin{2};
        end
    else
        h = gca;
        N = varargin{1};
    end
end
end

function newTicks = getNewTickValues(limits, N)
start = ceil(limits(1)/(pi/N))*pi/N;
stop = limits(2);
newTicks = start: 1/N*pi : stop;
end

function labels = getNewTickLabelStrings(newTicks)
labels = cell(size(newTicks));
for i=1:length(labels)
    [n,d] = rat(newTicks(i)/pi, 1e-6);
    if n==0
        labels{i} = '0';
    elseif d==1
        if n==1
            labels{i} = '$\pi$';
        elseif n==-1
            labels{i} = '$-\pi$';
        else
            labels{i} = sprintf('$%d\\pi$',n);
        end
    else
        if n==1
            labels{i} = sprintf('$\\frac{\\pi}{%d}$',d);
        elseif n==-1
            labels{i} = sprintf('$\\frac{-\\pi}{%d}$',d);
        else
            labels{i} = sprintf('$\\frac{%d\\pi}{%d}$',n,d);
        end
    end
end
end