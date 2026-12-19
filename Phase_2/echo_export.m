function echo_export(fig,folder,name)
%ECHO_EXPORT Write a labelled PNG for the report.
    exportgraphics(fig,fullfile(folder,[name '.png']),'Resolution',145);
    if strcmp(fig.Visible,'off'), close(fig); end
end
