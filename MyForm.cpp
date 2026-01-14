#include "MyForm.h"
#include <Windows.h>
#include <vcclr.h>
using namespace boostUI;
using namespace System;
using namespace System::Windows::Forms;
using namespace System::IO;
using namespace System::Data;
using namespace System::Collections;
using namespace System::ComponentModel;



[STAThreadAttribute]

int WINAPI WinMain(HINSTANCE, HINSTANCE, LPSTR, int) {

	Application::EnableVisualStyles();
	Application::SetCompatibleTextRenderingDefault(false);
	Application::Run(gcnew MyForm);

	SetConsoleOutputCP(65001);
	SetConsoleCP(65001);
	return 0;
}