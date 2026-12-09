<?php
chdir(__DIR__);
require_once("../data/protutils.php");
require_once("../data/odorutils.php");

$wid = count($odors);
$hei = count($prots);
$im = imagecreatetruecolor($wid, $hei);


$x = $y = 0;
chdir(__DIR__);
foreach ($prots as $protid => $p)
{
    $fam = family_from_protid($protid);
    $dockpath = "../out/$fam/$protid";
    foreach ($odors as $oid => $o)
    {
        $pair = $o ? empirical_pair($protid, $oid) : null;
        $oname = $o['full_name'];
        $onameu = str_replace(" ", "_", $oname);
        $fname = "$dockpath/$protid~$onameu.active.dock";

        $docked = false;
        $success = false;
        if (file_exists($fname))
        {
            $c = file_get_contents($fname);
            $matches = [];
            preg_match("/[0-9]+ pose[(]?s?[)]? found.?/", $c, $matches);
            if (count($matches))
            {
                $docked = true;
                $poses = intval($matches[0]);
                $success = ($poses > 0);
            }
        }

        if ($pair)
        {
            $cls = @$pair['classification'] ?: "na";

            switch ($cls)
            {
                case "na":          // the most common
                if ($docked)
                {
                    if ($success) $color = imagecolorallocate($im, 255, 224, 40);
                    else $color = imagecolorallocate($im, 40, 160, 40);
                }
                else $color = imagecolorallocate($im, 40, 40, 40);
                break;
                
                case "vwa":
                case "wa":
                if ($docked)
                {
                    if ($success) $color = imagecolorallocate($im, 96, 255, 96);
                    else $color = imagecolorallocate($im, 192, 160, 128);
                }
                else $color = imagecolorallocate($im, 128, 128, 128);
                break;
                
                case "pa":
                if ($docked)
                {
                    if ($success) $color = imagecolorallocate($im, 96, 255, 160);
                    else $color = imagecolorallocate($im, 192, 176, 160);
                }
                else $color = imagecolorallocate($im, 160, 160, 160);
                break;
                
                case "a":
                case "sa":
                case "vsa":
                if ($docked)
                {
                    if ($success) $color = imagecolorallocate($im, 0, 255, 0);
                    else $color = imagecolorallocate($im, 255, 0, 0);
                }
                else $color = imagecolorallocate($im, 208, 208, 208);
                break;

                case "ia":
                default:
                if ($docked)
                {
                    if ($success) $color = imagecolorallocate($im, 255, 128, 0);
                    else $color = imagecolorallocate($im, 0, 255, 0);
                }
                else $color = imagecolorallocate($im, 0, 0, 128);
                break;                
            }
        }
        else $color = imagecolorallocate($im, 32, 32, 32);

        imagesetpixel($im, $x, $y, $color);
        $x++;
    }
    $x = 0;
    $y++;
}

header('Content-Type: image/png');
header('Content-Disposition: inline; filename="barchart.png"');
imagepng($im);