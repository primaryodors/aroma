<?php
chdir(__DIR__);
require_once("../data/protutils.php");
require_once("../data/odorutils.php");
require_once("../data/statistics.php");
require_once("receptor_notes.php");
$treenodes = json_decode(file_get_contents("../data/tree_nodes.json"), true);

$note = @$_REQUEST['n'];
if (!$note)
{
    header("Location: odorants.php");
    exit;
}

$correlations = receptor_note_correlations();

$orlist = [];
foreach ($correlations as $orid => $ornotes)
{
    if (!isset($ornotes[$note])) continue;

    $orlist[$orid] = floatval($ornotes[$note]);
}

$max = count($orlist) ? max($orlist) : 0;
arsort($orlist);

$page_title = $note;
include("header.php");

echo "<h1>Receptors that correlate to $note</h1>";
if (!count($orlist)) die("Insufficient data.");
echo "<div style=\"height: 100%; overflow-y: scroll;\">";
echo "<table width=\"50%\">\n";
foreach ($orlist as $orid => $strength)
{
    if ($strength < 0.25 * $max) break;
    $width = $strength * 100.0 / $max;
    if (preg_match("/^[01]+$/", $orid))
    {
        if (isset($treenodes[$orid]))
        {
            echo "<tr><th width=\"5%\" style=\"white-space: nowrap;\"><a href=\"receptors.php?tree=1&bt=$orid\">{$treenodes[$orid]}</a></th>
                <td><div style=\"display: inline-block; background-color: #ffc; width: $width%;\">&nbsp;</div></td></tr>\n";
        }
        else echo "\n<!-- unnamed node $orid --->";
        continue;
    }
    echo "<tr><th width=\"5%\" style=\"white-space: nowrap;\"><a href=\"receptor.php?r=$orid\">$orid</a></th>
        <td><div style=\"display: inline-block; background-color: #ffc; width: $width%;\">&nbsp;</div></td></tr>\n";
}
