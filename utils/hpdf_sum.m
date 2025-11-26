function [pdf, xpdf] = hpdf_sum(data, varargin)

[pdf, edges] = histcounts(data,varargin{:});

pdf = pdf/sum(pdf)/(edges(2)-edges(1));
xpdf = (edges(2:end) + edges(1:end-1)) / 2;
end