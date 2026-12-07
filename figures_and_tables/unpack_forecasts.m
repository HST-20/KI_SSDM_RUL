function unpack_forecasts(outputs)
%UNPACK_FORECASTS Unzip the forecast tables next to their archives, once.
q=dir(fullfile(outputs,'**','forecasts_*.zip'));
for i=1:numel(q)
 f=fullfile(q(i).folder,strrep(q(i).name,'.zip','.csv'));if ~isfile(f),unzip(fullfile(q(i).folder,q(i).name),q(i).folder);end
end
end
