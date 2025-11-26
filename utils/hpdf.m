function [pdf, xpdf] = hpdf(data, varargin)

[pdf, edges] = histcounts(data,varargin{:},'normalization','pdf');

xpdf = (edges(2:end) + edges(1:end-1)) / 2;
end