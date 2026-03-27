<html>
<body>
<?php echo "Hello World"; ?>
</br>

<?php
include("includes/schleife");
?>

</br></br>
<a>Ein Wort__________________Wie Oft?</a><br>
       <FORM ACTION="tuwas.php" METHOD=POST>
                               <INPUT NAME="name">
				<INPUT NAME="Anz">
                               <INPUT TYPE="submit">
                               </FORM>

<a>Datei auslesen:</a></br>
<?php
	$leseDat=fopen("tmp/text","r");
	echo "geoeffnet<br>";
	while (!feof($leseDat)) 
	{
         $zeile = fgets($leseDat,1000);
         echo $zeile;
      	}
	 fclose($leseDat);
?>

</body>
</html>
