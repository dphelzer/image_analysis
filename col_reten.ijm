// Collagen Retention Macro
// Pipeline: Clear Outside ROI → Background Subtract → B&C Adjust → Threshold → Measure
// Run this after opening your pre and post images

// ---- USER SETTINGS --- edit these per sample ----
var rollingBallRadius = 50;
var bcMin = 0;    // Set this from your pre-image each sample
var bcMax = 1000; // Set this from your pre-image each sample
// -------------------------------------------------

macro "Collagen Retention Analysis" {

	// Setup measurements
	run("Set Measurements...", "area limit redirect=None decimal=3");
	
	// Create results table
	if (isOpen("Results")) { selectWindow("Results"); run("Close"); }

	// ---- PROCESS PRE IMAGE ----
	// User selects pre image
	waitForUser("PRE IMAGE", "1. Click on your PRE image to make it active\n2. Draw your polygon ROI around the tissue\n3. Press T to add to ROI Manager\n4. Click OK when done");
	
	preTitle = getTitle();
	
	// Clear outside ROI
	roiManager("Select", 0);
	clearOutside();
	
	// Background subtraction
	run("Subtract Background...", "rolling=" + rollingBallRadius + " sliding");
	
	// B&C adjustment - pause to let user set values
	waitForUser("B&C PRE", "Adjust Brightness/Contrast (Shift+C to open)\nTweak freely until collagen is visible\nNOTE your Min/Max values\nClick Apply then click OK");
	run("Apply LUT");
	
	// Threshold
	run("8-bit");
	run("Auto Local Threshold", "method=Phansalkar radius=15 parameter_1=0 parameter_2=0 white");
	
	// Measure
	roiManager("Select", 0);
	run("Measure");
	preArea = getResult("Area", nResults-1);
	
	// ---- PROCESS POST IMAGE ----
	waitForUser("POST IMAGE", "1. Click on your POST image to make it active\n2. Click OK — ROI will be transferred from pre\n\nMake sure POST image is the active window!");
	
	postTitle = getTitle();
	
	// Transfer ROI to post image
	roiManager("Select", 0);

	// Allow user to reposition ROI manually
	waitForUser("REPOSITION ROI", "The ROI has been transferred to the POST image\n1. Switch to Rectangle tool\n2. Hover INSIDE the ROI until cursor changes\n3. Drag to reposition over tissue\n4. Press T to UPDATE it in ROI Manager\n5. Click OK when happy with position");

	// Update ROI manager with moved ROI
	roiManager("Update");

	// Clear outside ROI
	clearOutside();
	
	// Background subtraction
	run("Subtract Background...", "rolling=" + rollingBallRadius + " sliding");
	
	// B&C - apply same values as pre
	waitForUser("B&C POST", "Adjust Brightness/Contrast (Shift+C to open)\nUse SAME Min/Max as pre image\nClick Apply then click OK");
	run("Apply LUT");
	
	// Threshold
	run("8-bit");
	run("Auto Local Threshold", "method=Phansalkar radius=15 parameter_1=0 parameter_2=0 white");
	
	// Measure
	roiManager("Select", 0);
	run("Measure");
	postArea = getResult("Area", nResults-1);

	// ---- CALCULATE RETENTION ----
	retention = (postArea / preArea) * 100;
	
	// Print summary
	print("\\Clear");
	print("=== COLLAGEN RETENTION RESULTS ===");
	print("Pre image:  " + preTitle);
	print("Post image: " + postTitle);
	print("Pre area:   " + preArea);
	print("Post area:  " + postArea);
	print("Retention:  " + retention + "%");
	print("==================================");
	
	// Clear ROI manager for next sample
	waitForUser("Done!", "Retention = " + d2s(retention, 1) + "%\n\nCheck the Log window for full results\nClick OK to clear ROI Manager for next sample");
	roiManager("Reset");
}

function clearOutside() {
	// Inverts selection and clears, then restores
	run("Make Inverse");
	run("Clear", "slice");
	run("Make Inverse"); // restore original ROI
}