<?php

function running_aroma_processes(): array
{
    $root = dirname(__DIR__);
    $prefix = "$root/";
    $running = [];
    foreach (@glob('/proc/[0-9]*/cmdline', GLOB_NOSORT) ?: [] as $file)
    {
        $cmdline = (string) @file_get_contents($file, false, null, 0, 8192);
        if ($cmdline === '') continue;

        $argv = explode("\0", rtrim($cmdline, "\0"));
        $process_dir = dirname($file);
        $executable = @readlink("$process_dir/exe");
        $offset = 0;
        if ($executable !== false && strpos($executable, "{$prefix}bin/") === 0)
        {
            $path = preg_replace('/ \(deleted\)\z/', '', $executable);
        }
        else
        {
            $launcher = basename($argv[0]);
            if (preg_match('/\A(?:(?:python|php)(?:[0-9]+(?:\.[0-9]+)*)?|bash|sh|dash)\z/', $launcher) === 1)
            {
                $offset = 1;
                while (isset($argv[$offset]) && preg_match('/\A(?:--|-[BEOefuvx]+)\z/', $argv[$offset]) === 1)
                    ++$offset;
            }

            $invoked = $argv[$offset] ?? '';
            if ($invoked === '' || $invoked[0] === '-') continue;
            if ($invoked[0] === '/') $path = @realpath($invoked);
            else
            {
                $cwd = @readlink("$process_dir/cwd");
                if ($cwd === false)
                {
                    // Linux can expose arguments while hiding the executable and working directory across users.
                    $relative = preg_replace('~\A(?:\./)+~', '', $invoked);
                    $pattern = $offset === 0 ? '~\Abin/[^/]+\z~' : '~\Ahm/[^/]+\.(?:py|php|sh)\z~';
                    if (($offset === 0 && $executable !== false) || preg_match($pattern, $relative) !== 1) continue;

                    $path = @realpath("$root/$relative");
                }
                else
                {
                    $path = @realpath("$cwd/$invoked");
                    if ($path === false && ($cwd === $root || strpos($cwd, $prefix) === 0))
                    {
                        // A script can change directories after its interpreter opens it.
                        $path = @realpath("$root/$invoked") ?: @realpath("$root/hm/$invoked");
                    }
                }
            }
        }

        if ($path === false || strpos($path, $prefix) !== 0) continue;
        $program = substr($path, strlen($prefix));
        if (strpos($program, 'bin/') !== 0 && ($offset === 0
            || preg_match('~\A(?:[^/]+|(?:hm|data|analysis|test|scripts|tools)/.+)\.(?:py|php|sh)\z~', $program) !== 1)) continue;

        $pid = (int) basename($process_dir);
        $running[$pid] = ['program' => $program, 'args' => array_slice($argv, $offset + 1)];
    }
    ksort($running);
    return $running;
}
