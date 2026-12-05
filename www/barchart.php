<?php
chdir(__DIR__);
require_once("../data/protutils.php");
require_once("../data/odorutils.php");

require_once("pair_display.php");

$dispcolors = json_decode(file_get_contents("../data/dispcolor.json"), true);

$bkcolor = [0x15, 0x1a, 0x37];

$bkcol_tetrapod = $bkcolor;
$bkcol_tetrapod[1] += 5;

$bkcol_fishlike = $bkcolor;
$bkcol_fishlike[2] += 13;

$bkcol_taar = $bkcolor;
$bkcol_taar[0] += 10;

$odor = find_odorant(@$_REQUEST['o']);
if (!$odor)
{
    header("Location: odorants.php");
    exit;
}

$mode = 'e';            // Empirical.
if (isset($_REQUEST["m"])) $mode = $_REQUEST["m"];

$pairs = [];
$p = [];

switch ($mode)
{
    case 'e':
    $pairs = array_filter(classified_pairs_for_odorant($odor['oid']), function ($pair) {
        return isset($pair['classification']);
    });
    break;

    case 'p':
    chdir(__DIR__);
    $dock_results = json_decode(file_get_contents("../predict/dock_results.json"), true);
    $odorname_under = str_replace(' ', '_', $odor["full_name"]);
    foreach ($dock_results ?? [] as $protid => $dr)
    {
        if (isset($dr[$odorname_under]))
        {
            $p[$protid] = floatval($dr[$odorname_under]["DockScore"]);
        }
    }
    break;

    default:
    die("Unsupported mode $mode.\n");
}

$res = 3;
$xbuf = 80;
$ybuf = 80;

foreach ($prots as $protid => $prot) if (family_from_protid($protid) == "MS4A") unset($prots[$protid]);

$w = count($prots)*$res + $xbuf;
$h = 300;

$im = imagecreatetruecolor($w, $h);
imagefilledrectangle($im, 0,0, $w,$h, imagecolorallocate($im,$bkcolor[0],$bkcolor[1],$bkcolor[2]));

$last4 = "";
$xmax = count($prots);
$dxmax = $xmax * $res + $xbuf/2;
foreach (array_keys($prots) as $x => $orid)
{
    $dx  = $x * $res + $xbuf/2;

    $first4 = substr($orid, 0, 4);

    if ($first4 != $last4)
    {
        switch ($first4)
        {
            case "OR1A":
            imagefilledrectangle($im, $dx,0, $dxmax,$h, imagecolorallocate($im,$bkcol_tetrapod[0],$bkcol_tetrapod[1],$bkcol_tetrapod[2]));
            break;

            case "OR51":
            imagefilledrectangle($im, $dx,0, $dxmax,$h, imagecolorallocate($im,$bkcol_fishlike[0],$bkcol_fishlike[1],$bkcol_fishlike[2]));
            break;

            case "TAAR":
            imagefilledrectangle($im, $dx,0, $dxmax,$h, imagecolorallocate($im,$bkcol_taar[0],$bkcol_taar[1],$bkcol_taar[2]));
            break;

            default:
            ;
        }
    }

    $last4 = $first4;
}

$pairs = array_intersect_key($pairs, $prots);
$p = array_intersect_key($p, $prots);
$tscale = ($h - $ybuf) / PAIR_CLASSIFICATION_LEVELS['vsa'];
$maxp = max(1, $p ? max($p) : 1);
$pscale = ($h - $ybuf) / $maxp;

$wine = imagecolorallocate($im, 64, 32, 48);
$blue = imagecolorallocate($im, 128, 160, 255);
$pink = imagecolorallocate($im, 192, 176, 218);
$gray = imagecolorallocate($im, 155, 160, 174);
$azure = imagecolorallocate($im, 32, 96, 255);
$sapphire = imagecolorallocate($im, 32, 16, 224);

function orclr($fam, $im = false)
{
    global $dispcolors;

    if ($im)
    {
        $rgb = orclr($fam, false);            // RECURSION!
        return imagecolorallocate($im, $rgb[0], $rgb[1], $rgb[2]);
    }

    if (isset($dispcolors[$fam])) return $dispcolors[$fam];
    else if (isset($dispcolors["OR$fam"])) return $dispcolors["OR$fam"];
    else return [0xff, 0xff, 0xff];
}

for ($i=1; $i<=14; $i++)
{
    $var = "or$i";
    $$var = orclr($i, $im);
}
for ($i=51; $i<=56; $i++)
{
    $var = "or$i";
    $$var = orclr($i, $im);
}

$taar = orclr("TAAR", $im);
$vn1r = orclr("VN1R", $im);

$base = $h-$ybuf/2;
$bsht = 8;

imageline($im, 0,$base, $w,$base, $blue);

if ($pairs)
{
    foreach (['vsa', 'sa', 'ma', 'wa', 'vwa'] as $code)
    {
        $y = $base - (int)round($tscale * pair_classification_level($code));
        imageline($im, 26, $y, $w - 26, $y, $wine);
        imagestring($im, 2, 4, min($y - 6, $base - imagefontheight(2)), $code, $blue);
    }
    imagestring($im, 2, 40, $h - 14,
        'pa dashed   na baseline tick   ia downward   ?? gray tick', $blue);
}

if (count($p))
{
    $step = max(0.5, floor($maxp / 7));
    for ($score = floor($maxp); $score > 0.1; $score -= $step)
    {
        $dy = intval($base-1 - $pscale*$score);

        imageline($im, $xbuf/3,$dy, $w-$xbuf/3,$dy, $sapphire);
        imagestring($im, 3, $w-$xbuf/10-$xbuf/13*strlen($score),$dy-8, $score, $azure);
    }
}

$bytree = [];
foreach ($prots as $rcpid => $pp)
{
    if (!isset($pp['btree'])) continue;
    $bytree[$pp['btree']] = $rcpid;
}

ksort($bytree, SORT_STRING);

foreach ($prots as $rcpid => $pp)
{
    if (!isset($pp['btree'])) $bytree[$rcpid] = $rcpid;
}

$texts = [];
$dybyx = [];
foreach (array_values($bytree) as $x => $orid)
{
    $fam = family_from_protid($orid);
    if ($fam == "MS4A") continue;
    switch (substr($orid,0,2))
    {   case 'OR':
        $bcol = 'or'.intval(preg_replace("/[^0-9]/","",substr($orid,2,2)));
        $bcol = $$bcol;
        break;

        case 'TA':
        $bcol = $taar;
        break;

        case 'VN':
        $bcol = $vn1r;
        break;

        case 'MS':
        $bcol = $ms4a;
        break;

        default:
        $bcol = $blue;
    }

    $dx  = $x * $res + $xbuf/2;
    $dy = $base;
    if (isset($pairs[$orid]))
    {
        $code = $pairs[$orid]['classification'] ?? null;
        $level = $code === 'a'
            ? (pair_classification_level('wa') + pair_classification_level('vwa')) / 2
            : pair_classification_level($code);
        if ($level > 0)
        {
            $dy = $base - (int)round($tscale * $level);
            if ($code === 'pa')
            {
                for ($y = $dy; $y < $base; $y += 7)
                    imageline($im, $dx, $y, $dx, min($base - 1, $y + 3), $bcol);
            }
            else imageline($im, $dx, $dy, $dx, $base - 1, $bcol);
        }
        elseif ($level < 0)
        {
            $start = $base + $bsht + 1;
            imageline($im, $dx, $start, $dx, $start + (int)round(-$tscale * $level) - 1, $bcol);
        }
        elseif ($level === 0) imageline($im, $dx, $base - 2, $dx, $base - 1, $bcol);
        else imageline($im, $dx, $base + $bsht + 1, $dx, $base + $bsht + 2, $gray);
    }

    if (isset($p[$orid]))
    {
        $dy = intval($base - 1 - $pscale * $p[$orid]);
        $prediction_base = $base;
        if ($dy >= $base)
        {
            $dy += $bsht + 1;
            $prediction_base += $bsht;
        }
        $opacity = intval(1.1 * (100-(floatval(@$prots[$orid]['expression'] ?: 100))));
        $tazure = imagecolorallocatealpha($im, 32, 96, 255, $opacity);
        imagefilledrectangle($im, $dx + 2, $prediction_base, $dx + $res - 1, $dy, $tazure);
    }
    $dybyx[$x] = $dy;

    imagefilledrectangle($im, $dx,$base, $dx+$res-1,$base+$bsht, $bcol);
}

foreach (array_values($bytree) as $x => $orid)
{
    $dx  = $x * $res + $xbuf/2;
	$dy = $dybyx[$x];
    if ($dy < $h/7) $dy = $h/7;
    $peak = true;
    $xl = min($x+5, count($bytree)-1);
    for ($lx = max($x-5, 0); $lx < $xl; $lx++)
    {
    	if ($lx == $x) continue;
    	if ($dy > (@$dybyx[$lx]+10)) $peak = false;
    }
    if ($peak && $dy < $h-44)
    {
        $fam = family_from_protid($orid);
        if (substr($fam, 0, 2) == "OR") $orcol = orclr(intval(substr($fam, 2)));
        else $orcol = orclr($fam);
        list($roudia, $gladsia, $bugiia) = $orcol;

        $lorid = (substr($orid, 0, 2) == "OR") ? substr($orid, 2) : (substr($orid, 0, 1).substr($orid, 4));

        $texts[] = [$dx, $dy-5, ($pairs[$orid]['classification'] ?? null) === 'pa' ? "($lorid)" : $lorid];
        if (max($roudia, $gladsia) < 64)
        {
            $roudia += 64;
            $gladsia += 64;
            $bugiia = min(255, $bugiia+64);
        }
        $txcol[] = imagecolorallocatealpha($im, intval($roudia), intval($gladsia), intval($bugiia), 24);
    }
}

if (!file_exists($fontfile = "assets/Montserrat.ttf"))
{
    $wofffile = str_replace(".ttf", ".woff2", $fontfile);
    $c = file_get_contents("https://fonts.gstatic.com/s/montserrat/v25/JTUHjIg1_i6t8kCHKm4532VJOt5-QNFgpCtr6Hw5aXo.woff2");
    $fp = fopen($wofffile, "wb");
    if (!$fp) die("Failed to open $wofffile for writing!");
    fwrite($fp, $c);
    fclose($fp);

    exec("woff2_decompress $wofffile");
}


$x = 53*$res;
$x1 = $x + 10*strlen($odor['full_name']);

foreach ($texts as $k => $txt)
{
    imagettftext($im, 9, 53, $txt[0], $txt[1], $txcol[$k], $fontfile, $txt[2]);

    if ($txt[0] >= $x && $txt[0] <= $x1) $x = $txt[0] + 50;
}

if (!$pairs && !$p)
{   
    imagettftext($im, 28, 0, $w*0.42, $h*0.44, $pink, $fontfile, "(no data)");
}

// Odorant Name
imagestring($im, 5, $x, 2, $odor['full_name'], $blue);

header('Content-Type: image/png');
header('Content-Disposition: inline; filename="barchart.png"');
imagepng($im);
