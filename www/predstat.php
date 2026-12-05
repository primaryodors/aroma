<?php
chdir(__DIR__);
require_once("../data/protutils.php");
require_once("../data/odorutils.php");
require_once("../data/statistics.php");

$file = "../predict/dock_results.json";
$dr = is_file($file) ? json_decode(file_get_contents($file), true) : [];

$corr = $fail = 0;

foreach ($dr ?? [] as $rcpid => $ligands)
{
    foreach ($ligands as $ligand => $result)
    {
        $odor = find_odorant($ligand);
        if (!$odor || empty($result['Predicted'])) continue;
        $pair = empirical_pair($rcpid, $odor['oid']);
        $code = $pair['classification'] ?? null;
        $agonist = is_agonist($pair) > 0;
        if (!$agonist && !in_array($code, ['na', 'ia'], true)) continue;
        if ((strtolower($result['Predicted']) === 'agonist') === $agonist) $corr++;
        else $fail++;
    }
}

if (!$corr && !$fail) $percent = 0;
else $percent = round(100.0 * $corr / ($corr+$fail), 2);

$page_title = "$percent% Prediction Status";
include("header.php");

?><h1>Prediction Status</h1>

<label for="pa">Prediction Accuracy:</label><br>
<progress id="pa" value="<?php echo $percent; ?>" max="100" style="width: 90%;"></progress> <?php echo $percent; ?>%

<script language="JavaScript">
window.setTimeout(function()
{
    window.location.reload();
}, 5*60*1000);
</script>
