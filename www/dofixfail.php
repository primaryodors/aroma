<?php

chdir(__DIR__);
require_once("../data/protutils.php");
require_once("../data/odorutils.php");
require_once __DIR__.'/request_utils.php';
require_once __DIR__.'/fixfail_utils.php';

if (!caller_shares_server_subnet())
{
    http_response_code(403);
    exit;
}

$protid = $_REQUEST['p'] ?? null;
$odornm = $_REQUEST['o'] ?? null;
if (!is_string($protid) || preg_match('/\A[A-Z][A-Z0-9]*\z/', $protid) !== 1 || !isset($prots[$protid])
    || !is_string($odornm) || $odornm === '' || $odornm[0] === '-'
    || strpbrk($odornm, "\0\r\n") !== false)
{
    http_response_code(400);
    exit;
}

$odor = find_odorant($odornm);
if (!$odor)
{
    http_response_code(404);
    exit;
}

$root = dirname(__DIR__);
$model = fixfail_model_path($protid, $odor['full_name']);
$outdir = realpath("$root/out");
$mdlpath = realpath("$root/$model");
if ($outdir === false || $mdlpath === false || strpos($mdlpath, "$outdir/") !== 0
    || !is_file($mdlpath))
{
    http_response_code(404);
    exit;
}

$command = 'exec nohup python3 '.escapeshellarg("$root/hm/fixfail.py")
    .' '.escapeshellarg($protid).' '.escapeshellarg($model).' loop';
$descriptors =
[
    0 => ['file', '/dev/null', 'r'],
    1 => ['file', "$root/fail_log", 'a'],
    2 => ['redirect', 1],
];
$process = function_exists('proc_open') ? @proc_open($command, $descriptors, $pipes, $root) : false;
if (!is_resource($process))
{
    http_response_code(503);
    exit;
}

proc_close($process);
