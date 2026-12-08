function [] = write_async(gene_corrs, out_file)
    % Writes gene_corrs to out_file (appending), under a directory lock.

    try
        lockDir = getLockDir(out_file, 120);
        cleanup = onCleanup(@() releaseLock(lockDir));
        writetable(gene_corrs, out_file, 'WriteMode', 'Append');
    catch ME
        backup = string(out_file) + ".mat";
        save(backup, 'gene_corrs');
        fprintf(2, 'write_async failed (%s). Results saved to %s\n', ME.message, backup);
        rethrow(ME);
    end
end

function releaseLock(lockDir)
    if isfolder(lockDir)
        rmdir(lockDir);
    end
end

function lockDir = getLockDir(out_file, timeout)
    % Uses a directory as an atomic lock
    lockDir = '../results/output' + string(keyHash(out_file)) + '.lockdir';
    elapsed = 0;

    % mkdir returns status=1 and msgID='' only if it successfully creates the directory.
    % If the directory already exists, it returns status=1 but with a warning msgID.
    [~, ~, msgID] = mkdir(lockDir);
    acquired = isempty(msgID);

    while ~acquired
        pause(1);                       % was java.lang.Thread.sleep; also works with -nojvm
        elapsed = elapsed + 1;

        if elapsed > timeout
            error('Timeout reached, could not acquire lock safely.');
        end

        % Try again
        [~, ~, msgID] = mkdir(lockDir);
        acquired = isempty(msgID);
    end
end